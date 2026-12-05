# =============================================================================
# 02_blood_robust_contrasts_muscle.R
# Sensitivity analysis: which CRC vs CTL differences are robust to the
# blood-content / biopsy-method confound?
#
# WHY: blood_pct differs strongly between CTL (~12%) and CRC (~39%) because of
# biopsy method, and the CTL and CRC blood ranges barely overlap. The
# blood-adjusted limma model therefore extrapolates the blood slope, and the
# unadjusted model is contaminated by blood. Neither alone is trustworthy for
# contrasts that involve CTL. A difference is called ROBUST here only if it
# holds under BOTH models, in the same direction, for a protein that is not
# itself blood-associated.
#
# INPUTS (written by 03_analysis/a_scripts/muscle/01_DA_analysis_muscle_FINAL.R)
#   limma_results_all_muscle.xlsx     -- no covariate        ("none")
#   limma_results_all_muscle_cv.xlsx  -- + blood_pct         ("blood_pct")
#   (optional) limma_results_all_muscle_cv2.xlsx -- + B_M_ratio; add it to
#   config$models to require agreement with that model too.
#   Each sheet carries blood_pct_r_within = Spearman r of the protein with
#   blood_pct after centering both on group means (within-group blood
#   association, independent of the group/method confound).
#
# PART A -- protein level, per contrast (Cancer, Residual; Training for
#   reference -- it compares the same subjects with the same method and
#   should be robust almost everywhere):
#     robust_up / robust_down : significant (config$sig_col < sig_thresh) in
#                               EVERY model, same logFC sign, AND (for
#                               config$blood_filter_contrasts only)
#                               |blood_pct_r_within| < config$blood_r_max
#     sig_blood_associated    : significant in every model, same sign, but
#                               the protein tracks blood within groups
#     model_dependent         : significant in some models only
#     direction_flip          : significant in >= 2 models with opposite signs
#     ns                      : not significant in any model
#
# PART B -- pathways, two complementary routes
#   B1. GSEA concordance: the SAME GSEA as 02_GSEA_ORA_FINAL.R (t-ranked;
#       Hallmark, Reactome, GO BP/CC/MF, KEGG; minGSSize 15, maxGSSize 500,
#       seed 26) run on each model's ranking. A pathway is ROBUST if
#       p.adjust < config$gsea_padj in every model with the same NES sign.
#       Also run on a LOW-BLOOD ranking (blood_pct model t, blood-associated
#       proteins removed) and reported alongside -- not required for the
#       robust call, but a pathway that disappears there leans on blood
#       proteins.
#   B2. ORA on the robust_up / robust_down protein lists (GO BP/CC/MF,
#       Reactome, Hallmark). Universe = proteins eligible to be robust
#       (low-blood proteins), so enrichment isn't driven by excluding
#       blood proteins.
#
# OUTPUTS: 99_sensitivity_analysis/b_reports/blood_robust_contrasts/
#   blood_robust_proteins_muscle.xlsx  -- per-protein calls, robust lists, counts
#   blood_robust_pathways_muscle.xlsx  -- GSEA concordance + ORA on robust sets
#   blood_robust_report_muscle.pdf/png -- protein + pathway concordance plots
#   robust_pathways_dotplot_muscle.pdf/png -- robust pathways to explore
# =============================================================================

# --- 0: Setup ----------------------------------------------------------------
# dplyr::select/count/desc/rename/first are namespaced on purpose:
# clusterProfiler / org.Hs.eg.db / AnnotationDbi mask them.
setwd(rprojroot::find_rstudio_root_file())
if (!requireNamespace("pacman", quietly = TRUE)) install.packages("pacman")
pacman::p_load(readxl, dplyr, tidyr, tibble, stringr, purrr, ggplot2, patchwork,
               scales, writexl)

source("07_figures/a_scripts/00_theme.R")   # colors, theme_cr()

# --- 1: Config ---------------------------------------------------------------
config <- list(
  limma_dir = "03_analysis/c_data/muscle/limma",
  # every model listed must agree for a "robust" call; first = reference
  models = c(
    none      = "limma_results_all_muscle.xlsx",
    blood_pct = "limma_results_all_muscle_cv.xlsx"
    # , bm_ratio = "limma_results_all_muscle_cv2.xlsx"
  ),
  contrasts   = c("Cancer", "Residual", "Training"),
  sig_col     = "Pi.Val",     # pipeline convention; also try "adj.P.Val", "P.Value"
  sig_thresh  = 0.05,
  blood_r_col = "blood_pct_r_within",
  blood_r_max = 0.3,          # |within-group r with blood| below this = low-blood protein
  # contrasts where the low-blood requirement applies (those comparing
  # against CTL across biopsy methods). Training compares the same subjects
  # at the same blood content, so blood-associated proteins are not
  # confounded there and are not excluded.
  blood_filter_contrasts = c("Cancer", "Residual"),
  # count tables are also reported for these criteria
  summary_criteria = c("P.Value", "Pi.Val", "adj.P.Val"),
  # pathway part
  run_gsea       = TRUE,      # needs clusterProfiler, org.Hs.eg.db, msigdbr
  gsea_contrasts = c("Cancer", "Residual", "Training"),
  gsea_padj      = 0.05,
  gsea_dbs       = c("Hallmark", "Reactome", "GO:BP", "GO:CC", "GO:MF", "KEGG"),
  run_lowblood_gsea = TRUE,
  run_ora        = TRUE,
  ora_dbs        = c("GO:BP", "GO:CC", "GO:MF", "Reactome", "Hallmark"),
  dotplot_top_n  = 25,        # robust pathways per contrast in the dot plot
  report_dir = "99_sensitivity_analysis/b_reports/blood_robust_contrasts",
  data_dir   = "99_sensitivity_analysis/c_data/blood_robust_contrasts"
)
dir.create(config$report_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(config$data_dir,   recursive = TRUE, showWarnings = FALSE)
rpt <- function(...) file.path(config$report_dir, ...)

CONTRAST_LABELS <- c(Cancer = "CRC vs CTL", Residual = "CRC+RET vs CTL",
                     Training = "CRC+RET vs CRC")
MODEL_NAMES <- names(config$models)
REF_MODEL   <- MODEL_NAMES[1]
CALL_LEVELS <- c("robust_up", "robust_down", "sig_blood_associated",
                 "model_dependent", "direction_flip", "ns")
CALL_COLORS <- c(robust_up = colors$red, robust_down = colors$blue,
                 sig_blood_associated = colors$purple, model_dependent = colors$orange,
                 direction_flip = "black", ns = "grey80")

# --- 2: Load limma results ---------------------------------------------------
read_model <- function(file, model) {
  path <- file.path(config$limma_dir, file)
  if (!file.exists(path)) stop("Missing limma results: ", path, " -- run 01_DA_analysis_muscle_FINAL.R")
  map_dfr(config$contrasts, \(cn) {
    read_excel(path, sheet = cn) |>
      transmute(contrast = cn, model = model, uniprot, gene, Ensembl,
                logFC, t, P.Value, adj.P.Val, Pi.Val,
                blood_r = .data[[config$blood_r_col]])
  })
}
res_long <- imap_dfr(config$models, read_model)

# blood association is a property of the protein, not the model -- take the
# reference model's value (identical across files when written)
blood_tbl <- res_long |>
  filter(model == REF_MODEL, contrast == config$contrasts[1]) |>
  dplyr::select(uniprot, gene, Ensembl, blood_r) |>
  dplyr::mutate(low_blood = !is.na(blood_r) & abs(blood_r) < config$blood_r_max)
message(sprintf("Low-blood proteins (|%s| < %.2f): %d of %d",
                config$blood_r_col, config$blood_r_max, sum(blood_tbl$low_blood), nrow(blood_tbl)))

# --- 3: Part A -- protein-level robustness -----------------------------------
classify_proteins <- function(sig_col) {
  res_long |>
    dplyr::select(contrast, model, uniprot, logFC, t, p = all_of(sig_col)) |>
    dplyr::mutate(sig = !is.na(p) & p < config$sig_thresh, dir = sign(logFC)) |>
    group_by(contrast, uniprot) |>
    summarise(
      n_sig     = sum(sig),
      all_sig   = all(sig),
      same_dir  = n_distinct(dir[sig]) == 1,
      dir_sig   = if (any(sig)) dplyr::first(dir[sig]) else NA_real_,
      .groups   = "drop"
    ) |>
    left_join(blood_tbl |> dplyr::select(uniprot, low_blood), by = "uniprot") |>
    dplyr::mutate(low_blood = low_blood | !contrast %in% config$blood_filter_contrasts) |>
    dplyr::mutate(call = case_when(
      n_sig >= 2 & !same_dir           ~ "direction_flip",
      all_sig & low_blood & dir_sig > 0 ~ "robust_up",
      all_sig & low_blood & dir_sig < 0 ~ "robust_down",
      all_sig                          ~ "sig_blood_associated",
      n_sig > 0                        ~ "model_dependent",
      TRUE                             ~ "ns"
    ),
    call = factor(call, levels = CALL_LEVELS))
}

calls <- classify_proteins(config$sig_col)

# wide per-protein table: estimates from every model side by side + call
protein_table <- res_long |>
  dplyr::select(contrast, model, uniprot, logFC, t, P.Value, adj.P.Val, Pi.Val) |>
  pivot_wider(names_from = model, values_from = c(logFC, t, P.Value, adj.P.Val, Pi.Val),
              names_glue = "{.value}_{model}") |>
  left_join(blood_tbl, by = "uniprot") |>
  left_join(calls |> dplyr::select(contrast, uniprot, call), by = c("contrast", "uniprot")) |>
  relocate(contrast, uniprot, gene, Ensembl, call, blood_r, low_blood) |>
  arrange(factor(contrast, levels = config$contrasts), call,
          .data[[paste0(config$sig_col, "_", REF_MODEL)]])

robust_lists <- protein_table |> filter(call %in% c("robust_up", "robust_down"))

# counts under several criteria
call_counts <- map_dfr(config$summary_criteria, \(sc) {
  classify_proteins(sc) |>
    dplyr::count(contrast, call, .drop = FALSE) |>
    dplyr::mutate(criterion = paste(sc, "<", config$sig_thresh))
}) |>
  pivot_wider(names_from = call, values_from = n, values_fill = 0) |>
  dplyr::mutate(contrast = factor(contrast, levels = config$contrasts)) |>
  arrange(criterion, contrast)

cat("\n=== Protein calls (", config$sig_col, "<", config$sig_thresh, ") ===\n")
print(calls |> dplyr::count(contrast, call) |> pivot_wider(names_from = call, values_from = n, values_fill = 0))

# --- 4: Part B1 -- GSEA concordance across models ----------------------------
gsea_long <- NULL
if (config$run_gsea) {
  pacman::p_load(clusterProfiler, org.Hs.eg.db, msigdbr)
  organism <- org.Hs.eg.db::org.Hs.eg.db

  msig_sets <- list(
    Hallmark = msigdbr::msigdbr(collection = "H"),
    Reactome = msigdbr::msigdbr(collection = "C2", subcollection = "CP:REACTOME")
  )

  as_tbl <- function(res, db) {
    if (is.null(res) || nrow(res@result) == 0) return(NULL)
    as_tibble(res@result) |>
      transmute(database = db, ID, Description, setSize, NES, pvalue, p.adjust, core_enrichment)
  }

  # identical settings to run_gsea_pipeline() in 02_GSEA_ORA_FINAL.R
  # (GO results NOT simplify()'d here, so the same terms are comparable
  # across models)
  run_gsea_all <- function(df) {
    set.seed(26)
    gl <- df |> filter(!is.na(t), !is.na(Ensembl)) |> distinct(Ensembl, .keep_all = TRUE)
    gene_list <- sort(setNames(gl$t, gl$Ensembl), decreasing = TRUE)
    out <- list()
    for (db in intersect(c("Hallmark", "Reactome"), config$gsea_dbs)) {
      s <- msig_sets[[db]]
      out[[db]] <- as_tbl(clusterProfiler::GSEA(
        gene_list, TERM2GENE = s |> dplyr::select(gs_name, ensembl_gene),
        TERM2NAME = s |> dplyr::select(gs_name, gs_description) |> distinct(),
        eps = 0, minGSSize = 15, maxGSSize = 500, pvalueCutoff = 1,
        pAdjustMethod = "BH", seed = 26, verbose = FALSE), db)
    }
    for (ont in c("BP", "CC", "MF")) {
      db <- paste0("GO:", ont)
      if (!db %in% config$gsea_dbs) next
      out[[db]] <- as_tbl(clusterProfiler::gseGO(
        geneList = gene_list, ont = ont, keyType = "ENSEMBL", seed = 26, eps = 0,
        minGSSize = 15, maxGSSize = 500, pvalueCutoff = 1, verbose = FALSE,
        OrgDb = organism, pAdjustMethod = "BH"), db)
    }
    if ("KEGG" %in% config$gsea_dbs) {
      ids <- clusterProfiler::bitr(names(gene_list), fromType = "ENSEMBL", toType = "ENTREZID", OrgDb = organism)
      ids <- ids[!duplicated(ids$ENSEMBL), ]
      eg  <- gene_list[ids$ENSEMBL]; names(eg) <- ids$ENTREZID
      eg  <- sort(eg[!duplicated(names(eg))], decreasing = TRUE)
      out[["KEGG"]] <- as_tbl(clusterProfiler::gseKEGG(
        geneList = eg, organism = "hsa", eps = 0, minGSSize = 15, maxGSSize = 500,
        pvalueCutoff = 1, seed = 26, pAdjustMethod = "BH", keyType = "ncbi-geneid"), "KEGG")
    }
    bind_rows(out)
  }

  rankings <- list()
  for (cn in config$gsea_contrasts) {
    for (m in MODEL_NAMES) {
      rankings[[paste(cn, m, sep = "|")]] <- res_long |> filter(contrast == cn, model == m)
    }
    if (config$run_lowblood_gsea) {
      # blood_pct model if present, else the reference model
      m_lb <- if ("blood_pct" %in% MODEL_NAMES) "blood_pct" else REF_MODEL
      rankings[[paste(cn, "lowblood", sep = "|")]] <- res_long |>
        filter(contrast == cn, model == m_lb) |>
        semi_join(blood_tbl |> filter(low_blood), by = "uniprot")
    }
  }

  gsea_long <- imap_dfr(rankings, \(df, key) {
    parts <- strsplit(key, "|", fixed = TRUE)[[1]]
    message(sprintf("GSEA: %s, %s ranking (%d proteins)", parts[1], parts[2], nrow(df)))
    run_gsea_all(df) |> dplyr::mutate(contrast = parts[1], ranking = parts[2], .before = 1)
  })
  saveRDS(gsea_long, file.path(config$data_dir, "gsea_by_model_muscle.rds"))
}

# Concordance call per pathway x contrast (works on any gsea_long with columns
# contrast, ranking, database, ID, Description, NES, p.adjust)
pathway_concordance <- function(gsea_long) {
  wide <- gsea_long |>
    dplyr::select(contrast, ranking, database, ID, Description, NES, p.adjust) |>
    pivot_wider(names_from = ranking, values_from = c(NES, p.adjust),
                names_glue = "{.value}_{ranking}")
  nes_cols <- paste0("NES_", MODEL_NAMES); p_cols <- paste0("p.adjust_", MODEL_NAMES)
  sig_mat <- as.matrix(wide[p_cols]) < config$gsea_padj
  sig_mat[is.na(sig_mat)] <- FALSE
  nes_mat <- sign(as.matrix(wide[nes_cols]))
  n_sig <- rowSums(sig_mat)
  dirs  <- ifelse(sig_mat, nes_mat, NA)
  same  <- apply(dirs, 1, \(x) n_distinct(x[!is.na(x)]) <= 1)
  wide |>
    dplyr::mutate(
      n_models_sig = n_sig,
      pathway_call = case_when(
        n_sig >= 2 & !same                     ~ "direction_flip",
        n_sig == length(MODEL_NAMES)           ~ "robust",
        n_sig > 0 & sig_mat[, 1]               ~ paste0(REF_MODEL, "_only"),
        n_sig > 0                              ~ "adjusted_only",
        TRUE                                   ~ "ns"
      ),
      robust_dir = if_else(pathway_call == "robust",
                           if_else(.data[[nes_cols[1]]] > 0, "up", "down"), NA_character_),
      max_padj_models = do.call(pmax, c(as.list(wide[p_cols]), na.rm = TRUE))
    ) |>
    arrange(factor(contrast, levels = config$contrasts), pathway_call != "robust", max_padj_models)
}

concord <- if (!is.null(gsea_long) && nrow(gsea_long) > 0) pathway_concordance(gsea_long) else NULL
if (!is.null(concord)) {
  cat("\n=== Pathway calls (GSEA p.adjust <", config$gsea_padj, "in every model, same NES sign) ===\n")
  print(concord |> dplyr::count(contrast, pathway_call) |>
          pivot_wider(names_from = pathway_call, values_from = n, values_fill = 0))
}

# --- 5: Part B2 -- ORA on robust protein lists -------------------------------
ora_robust <- NULL
if (config$run_ora && nrow(robust_lists) > 0) {
  pacman::p_load(clusterProfiler, org.Hs.eg.db, msigdbr)
  organism <- org.Hs.eg.db::org.Hs.eg.db
  universe_for <- function(cn) {
    ens <- if (cn %in% config$blood_filter_contrasts) blood_tbl |> filter(low_blood) |> pull(Ensembl)
           else blood_tbl$Ensembl
    ens <- unique(na.omit(ens))
    list(ens = ens, eg = clusterProfiler::bitr(ens, "ENSEMBL", "ENTREZID", organism)$ENTREZID)
  }
  msig_ora <- list(
    Hallmark = msigdbr::msigdbr(collection = "H"),
    Reactome = msigdbr::msigdbr(collection = "C2", subcollection = "CP:REACTOME")
  )

  run_ora_set <- function(ens, uni) {
    if (length(ens) < 5) return(NULL)
    universe_ens <- uni$ens; universe_eg <- uni$eg
    eg <- clusterProfiler::bitr(ens, "ENSEMBL", "ENTREZID", organism)$ENTREZID
    out <- list()
    for (ont in c("BP", "CC", "MF")) {
      db <- paste0("GO:", ont); if (!db %in% config$ora_dbs) next
      r <- tryCatch(clusterProfiler::enrichGO(
        gene = eg, universe = universe_eg, OrgDb = organism, ont = ont,
        pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1, readable = TRUE),
        error = \(e) NULL)
      if (!is.null(r)) out[[db]] <- as_tibble(r@result) |> dplyr::mutate(database = db)
    }
    for (db in intersect(c("Hallmark", "Reactome"), config$ora_dbs)) {
      s <- msig_ora[[db]]
      r <- tryCatch(clusterProfiler::enricher(
        gene = ens, universe = universe_ens,
        TERM2GENE = s |> dplyr::select(gs_name, ensembl_gene),
        TERM2NAME = s |> dplyr::select(gs_name, gs_description) |> distinct(),
        pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1),
        error = \(e) NULL)
      if (!is.null(r)) out[[db]] <- as_tibble(r@result) |> dplyr::mutate(database = db)
    }
    bind_rows(out)
  }

  ora_robust <- robust_lists |>
    group_by(contrast, call) |>
    group_modify(\(d, k) {
      r <- run_ora_set(unique(na.omit(d$Ensembl)), universe_for(k$contrast))
      if (is.null(r) || nrow(r) == 0) tibble() else r
    }) |>
    ungroup()
  if (nrow(ora_robust) > 0) {
    ora_robust <- ora_robust |>
      dplyr::select(contrast, robust_set = call, database, ID, Description, GeneRatio, BgRatio,
                    pvalue, p.adjust, geneID, Count) |>
      arrange(contrast, robust_set, p.adjust)
  }
}

# --- 6: Export tables --------------------------------------------------------
readme <- tibble(Note = c(
  sprintf("Models required to agree: %s. Criterion: %s < %.2f. Low-blood: |%s| < %.2f (required for %s only).",
          paste(MODEL_NAMES, collapse = " + "), config$sig_col, config$sig_thresh,
          config$blood_r_col, config$blood_r_max, paste(config$blood_filter_contrasts, collapse = ", ")),
  "Calls: robust_up/down = significant in every model, same direction, low-blood protein; sig_blood_associated = same but protein tracks blood within groups; model_dependent = significant in some models only; direction_flip = opposite signs; ns = none.",
  "Training compares the same subjects with the same biopsy method -- expected to be robust; Cancer/Residual compare CRC with CTL across biopsy methods.",
  "Robust calls remove blood-driven and adjustment-driven differences, but NOT other biopsy-method differences (e.g. depth, connective tissue, vessels). Treat CRC vs CTL robust lists as exploratory.",
  paste("Generated by 02_blood_robust_contrasts_muscle.R on", Sys.Date())
))

write_xlsx(c(
  list(README = readme, call_counts = call_counts),
  set_names(map(config$contrasts, \(cn) robust_lists |> filter(contrast == cn)),
            paste0("robust_", config$contrasts)),
  list(all_proteins = protein_table)
), rpt("blood_robust_proteins_muscle.xlsx"))

if (!is.null(concord) || !is.null(ora_robust)) {
  pw_sheets <- list(README = tibble(Note = c(
    sprintf("GSEA as in 02_GSEA_ORA_FINAL.R (t-ranked, minGSSize 15, maxGSSize 500, seed 26), run per model. robust = p.adjust < %.2f in every model (%s), same NES sign.",
            config$gsea_padj, paste(MODEL_NAMES, collapse = ", ")),
    "lowblood columns: GSEA on the blood_pct-model ranking after removing blood-associated proteins (reported, not required).",
    "ORA: robust_up / robust_down protein lists; universe = low-blood proteins for CTL contrasts (all proteins for Training); BH; all terms kept (filter p.adjust yourself).",
    paste("Generated by 02_blood_robust_contrasts_muscle.R on", Sys.Date())
  )))
  if (!is.null(concord)) {
    pw_sheets <- c(pw_sheets,
      list(gsea_robust = concord |> filter(pathway_call == "robust")),
      set_names(map(config$gsea_contrasts, \(cn) concord |> filter(contrast == cn)),
                paste0("gsea_all_", config$gsea_contrasts)))
  }
  if (!is.null(ora_robust) && nrow(ora_robust) > 0) pw_sheets$ora_robust_sets <- ora_robust
  write_xlsx(pw_sheets, rpt("blood_robust_pathways_muscle.xlsx"))
}

# --- 7: Figures --------------------------------------------------------------
lab_contrast <- \(x) factor(CONTRAST_LABELS[x], levels = CONTRAST_LABELS[config$contrasts])
m_ref <- REF_MODEL; m_alt <- MODEL_NAMES[2]

# (a) protein t, reference vs blood-adjusted model, coloured by call
prot_plot_df <- protein_table |>
  dplyr::mutate(contrast_lab = lab_contrast(contrast), call = factor(call, levels = CALL_LEVELS))
call_n <- prot_plot_df |> dplyr::count(contrast_lab, call) |>
  group_by(contrast_lab) |>
  summarise(lab = paste0(sprintf("%s: %d", call, n)[call != "ns"], collapse = "\n"), .groups = "drop")

p_prot <- ggplot(prot_plot_df, aes(.data[[paste0("t_", m_ref)]], .data[[paste0("t_", m_alt)]])) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey60") +
  geom_hline(yintercept = 0, colour = "grey85") + geom_vline(xintercept = 0, colour = "grey85") +
  geom_point(data = ~ filter(.x, call == "ns"), colour = "grey85", size = 0.5) +
  geom_point(data = ~ filter(.x, call != "ns"), aes(colour = call), size = 0.9, alpha = 0.8) +
  geom_text(data = call_n, aes(x = -Inf, y = Inf, label = lab), inherit.aes = FALSE,
            hjust = -0.05, vjust = 1.1, size = 2.5, lineheight = 0.9) +
  scale_colour_manual(values = CALL_COLORS, drop = FALSE, name = NULL) +
  facet_wrap(~ contrast_lab, nrow = 1) +
  labs(x = paste0("t (", m_ref, " model)"), y = paste0("t (", m_alt, " model)"),
       title = sprintf("Protein calls: %s < %.2f in every model, same direction, |within-group blood r| < %.2f",
                       config$sig_col, config$sig_thresh, config$blood_r_max)) +
  theme_cr(base_size = 9, title_hjust = 0) +
  theme(legend.position = "top")

report_plots <- list(p_prot)

# (b) pathway NES, reference vs blood-adjusted ranking
PATH_COLORS <- c(robust = colors$green_dark, direction_flip = "black",
                 adjusted_only = colors$orange, ns = "grey85")
PATH_COLORS[paste0(REF_MODEL, "_only")] <- colors$purple
if (!is.null(concord)) {
  pw_df <- concord |>
    dplyr::mutate(contrast_lab = lab_contrast(contrast),
                  pathway_call = factor(pathway_call, levels = names(PATH_COLORS)))
  pw_n <- pw_df |> dplyr::count(contrast_lab, pathway_call) |>
    group_by(contrast_lab) |>
    summarise(lab = paste0(sprintf("%s: %d", pathway_call, n)[pathway_call != "ns"], collapse = "\n"),
              .groups = "drop")
  p_pw <- ggplot(pw_df, aes(.data[[paste0("NES_", m_ref)]], .data[[paste0("NES_", m_alt)]])) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey60") +
    geom_hline(yintercept = 0, colour = "grey85") + geom_vline(xintercept = 0, colour = "grey85") +
    geom_point(data = ~ filter(.x, pathway_call == "ns"), colour = "grey85", size = 0.5) +
    geom_point(data = ~ filter(.x, pathway_call != "ns"), aes(colour = pathway_call), size = 1, alpha = 0.8) +
    geom_text(data = pw_n, aes(x = -Inf, y = Inf, label = lab), inherit.aes = FALSE,
              hjust = -0.05, vjust = 1.1, size = 2.5, lineheight = 0.9) +
    scale_colour_manual(values = PATH_COLORS, drop = FALSE, name = NULL) +
    facet_wrap(~ contrast_lab, nrow = 1) +
    labs(x = paste0("NES (", m_ref, " ranking)"), y = paste0("NES (", m_alt, " ranking)"),
         title = sprintf("Pathway calls: GSEA p.adjust < %.2f under every model, same NES sign", config$gsea_padj)) +
    theme_cr(base_size = 9, title_hjust = 0) +
    theme(legend.position = "top")
  report_plots <- c(report_plots, list(p_pw))
}

report <- wrap_plots(report_plots, ncol = 1) +
  plot_annotation(title = "Blood-robust contrasts -- muscle",
                  subtitle = sprintf("Models: %s", paste(MODEL_NAMES, collapse = " + ")),
                  theme = theme(plot.title = element_text(face = "bold", size = 13)))
ggsave(rpt("blood_robust_report_muscle.pdf"), report, width = 12, height = 4.5 * length(report_plots) + 0.6,
       device = cairo_pdf)
ggsave(rpt("blood_robust_report_muscle.png"), report, width = 12, height = 4.5 * length(report_plots) + 0.6,
       dpi = 150, bg = "white")

# (c) robust-pathway dot plot for exploring: top N robust per contrast,
#     columns = rankings (each model + lowblood), fill = NES, size = -log10 p.adj
if (!is.null(concord) && any(concord$pathway_call == "robust")) {
  rank_levels <- c(MODEL_NAMES, if (config$run_lowblood_gsea) "lowblood")
  top_robust <- concord |>
    filter(pathway_call == "robust") |>
    group_by(contrast) |> slice_min(max_padj_models, n = config$dotplot_top_n, with_ties = FALSE) |>
    ungroup()
  dot_df <- top_robust |>
    dplyr::select(contrast, database, ID, Description, max_padj_models,
                  starts_with("NES_"), starts_with("p.adjust_")) |>
    pivot_longer(c(starts_with("NES_"), starts_with("p.adjust_")),
                 names_to = c(".value", "ranking"), names_pattern = "^(NES|p.adjust)_(.*)$") |>
    filter(ranking %in% rank_levels) |>
    dplyr::mutate(
      ranking  = factor(ranking, levels = rank_levels),
      # keep descriptions as written; only reformat ALL_CAPS_ID-style names
      label    = str_trunc(if_else(str_detect(Description, "^[A-Z0-9_]+$"),
                                   str_to_sentence(str_replace_all(Description, "_", " ")),
                                   Description), 55),
      neglogp  = pmin(-log10(p.adjust), 15),
      sig      = !is.na(p.adjust) & p.adjust < config$gsea_padj,
      contrast_lab = lab_contrast(contrast)
    ) |>
    group_by(contrast) |>
    dplyr::mutate(label = factor(paste(contrast, label, sep = "||"),
                                 levels = rev(unique(paste(contrast, label, sep = "||")[order(max_padj_models)])))) |>
    ungroup()
  p_dot <- ggplot(dot_df, aes(ranking, label)) +
    geom_point(aes(fill = NES, size = neglogp, colour = sig), shape = 21, stroke = 0.5, na.rm = TRUE) +
    scale_fill_gradient2(low = colors$blue, mid = "white", high = colors$red, midpoint = 0,
                         limits = c(-3, 3), oob = squish) +
    scale_size_continuous(range = c(0.6, 5), limits = c(0, 15), name = "-log10(p.adj)") +
    scale_colour_manual(values = c(`TRUE` = "black", `FALSE` = "grey75"), guide = "none") +
    scale_y_discrete(labels = \(x) sub("^.*\\|\\|", "", x)) +
    facet_wrap(~ contrast_lab, scales = "free_y", nrow = 1) +
    labs(x = "Ranking", y = NULL,
         title = sprintf("Top %d blood-robust pathways per contrast", config$dotplot_top_n),
         subtitle = "Robust = significant under every model, same NES sign; 'lowblood' = blood-associated proteins removed (not required)") +
    theme_cr(base_size = 8, title_hjust = 0) +
    theme(axis.text.y = element_text(size = 6.5), axis.text.x = element_text(angle = 30, hjust = 1),
          panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3),
          legend.position = "right")
  h <- 1.2 + 0.16 * max(table(top_robust$contrast))
  ggsave(rpt("robust_pathways_dotplot_muscle.pdf"), p_dot, width = 14, height = h, device = cairo_pdf,
         limitsize = FALSE)
  ggsave(rpt("robust_pathways_dotplot_muscle.png"), p_dot, width = 14, height = h, dpi = 150,
         bg = "white", limitsize = FALSE)
}

saveRDS(list(config = config, calls = calls, protein_table = protein_table,
             call_counts = call_counts, gsea_long = gsea_long, concordance = concord,
             ora_robust = ora_robust),
        file.path(config$data_dir, "blood_robust_contrasts_muscle.rds"))
message("Done. Reports in ", config$report_dir)

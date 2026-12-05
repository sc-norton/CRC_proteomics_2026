# =============================================================================
# 05_module_assessment_plasma.R
# Plasma WGCNA -- module-by-module evidence report, to decide IF and WHAT to
# report from 04_wgcna_plasma.R.
#
# Why: different summaries of the same module can disagree. Turquoise, for
# example, has CRC vs CTL AUC 0.86 (FDR 0.04) but a Tukey-adjusted mixed-model
# p of 0.08 and no module-membership vs gene-significance (MM-GS) correlation
# in that contrast. This script puts every line of evidence side by side and
# asks what is actually driving each eigengene.
#
# Reads (all produced by 04_wgcna_plasma.R, nothing refit there):
#   05_wgcna/c_data/plasma/report_data_plasma.rds -- MEs, membership, kME, ORA, fry...
#   02_imputation/c_data/plasma/plasma_imputed_dalist.RDS -- expression + annotation
#
# Sections
#   1. Composition   size, variance explained by the eigengene, hubs (gene
#                    symbols), immunoglobulin (Ig) share, single-peptide
#                    share, top GO:BP term and the kME of the proteins that
#                    carry it ("does the label describe the hubs?")
#   2. Group tests   per module x contrast, every method side by side:
#                    unpaired ROC AUC + Wilcoxon (CTL contrasts), paired /
#                    rank AUC + signed-rank (Training), lmer estimate with
#                    RAW and Tukey p, fry (whole set), MM-GS correlation
#   3. Drivers       the same tests on sub-scores (mean z of: all members,
#                    Ig members, non-Ig members, top-GO-term members, top-kME
#                    quartile) + fry on those subsets -> which part of the
#                    module carries the group difference
#   4. Robustness    leave-one-out AUC; group effect with age / sex / BMI /
#                    fat % added one at a time (CTL contrasts)
#   5. Checklist     pass/fail per module x contrast + an auto-written note
#
# Outputs: 05_wgcna/b_reports/plasma/05_module_assessment/
#   module_assessment_plasma.pdf  -- multipage report
#   module_assessment_plasma.xlsx -- every table behind it + summary notes
#   05_wgcna/c_data/plasma/05_module_assessment/module_assessment_plasma.rds
# =============================================================================

# --- 0: Setup ----------------------------------------------------------------
# dplyr verbs are namespaced where Bioconductor masks them (select/count/first).
setwd(rprojroot::find_rstudio_root_file())
if (!requireNamespace("pacman", quietly = TRUE)) install.packages("pacman")
pacman::p_load(dplyr, tidyr, tibble, stringr, purrr, ggplot2, patchwork, scales,
               openxlsx, pROC, lme4, lmerTest, emmeans, ggrepel)
if (!requireNamespace("limma", quietly = TRUE)) BiocManager::install("limma")

# --- Configuration -----------------------------------------------------------
config <- list(
  report_rds  = "05_wgcna/c_data/plasma/report_data_plasma.rds",
  dalist_path = "02_imputation/c_data/plasma/plasma_imputed_dalist.RDS",
  theme_file  = "07_figures/a_scripts/00_theme.R",
  report_dir  = "05_wgcna/b_reports/plasma/05_module_assessment",
  data_dir    = "05_wgcna/c_data/plasma/05_module_assessment",
  out_stem    = "module_assessment_plasma",
  group_col   = "cancer_time",
  subject_col = "pid",
  contrasts   = list(Cancer   = c(from = "CTL_T1", to = "CRC_T1"),
                     Residual = c(from = "CTL_T1", to = "CRC_T2"),
                     Training = c(from = "CRC_T1", to = "CRC_T2")),
  paired_contrasts = "Training",
  covariates  = c(age = "age", sex = "sex", BMI = "pre_BMI", fat_pct = "pre_fat_pct"),
  ig_pattern  = "^(IG[HKL]|JCHAIN)",   # immunoglobulin genes
  n_hubs      = 10,
  ora_padj    = 0.05,
  sig         = 0.05,
  # checklist thresholds
  loo_auc_margin = 0.20,   # LOO AUC must stay >= 0.5 + margin (or <= 0.5 - margin)
  ig_flag_share  = 0.25    # flag if > 25% of members, or most hubs, are Ig
)
dir.create(config$report_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(config$data_dir,   recursive = TRUE, showWarnings = FALSE)
rpt <- function(...) file.path(config$report_dir, ...)

source(config$theme_file)

CONTRAST_LABELS <- c(Cancer = "CRC vs CTL", Residual = "CRC+RET vs CTL", Training = "CRC+RET vs CRC")
GROUP_LABELS    <- c(CTL_T1 = "CTL", CRC_T1 = "CRC", CRC_T2 = "CRC+RET")

# --- 1: Load -----------------------------------------------------------------
for (f in c(config$report_rds, config$dalist_path)) if (!file.exists(f)) stop("Missing ", f)
rd  <- readRDS(config$report_rds)
dal <- readRDS(config$dalist_path)

meta <- if ("sample_id" %in% colnames(dal$metadata)) as_tibble(dal$metadata) else
  as_tibble(dal$metadata, rownames = "sample_id")
expr <- dal$data                                     # proteins x samples
samples <- intersect(rownames(rd$MEs), colnames(expr))
expr <- expr[rownames(rd$kME), samples, drop = FALSE] # network protein set + samples
meta <- meta |> filter(sample_id %in% samples) |> dplyr::slice(match(samples, sample_id)) |>
  dplyr::mutate(group = factor(.data[[config$group_col]], levels = names(GROUP_LABELS)),
                pid = .data[[config$subject_col]])
stopifnot(identical(meta$sample_id, colnames(expr)))

annot <- tibble(protein = dal$annotation$uniprot_id,
                gene    = coalesce(na_if(dal$annotation$gene, ""), dal$annotation$uniprot_id),
                n_seq   = dal$annotation$n_seq)

membership <- rd$module_membership |>
  left_join(annot, by = "protein") |>
  dplyr::mutate(kME = map2_dbl(protein, module, \(p, m) rd$kME[p, m]),
                is_ig = str_detect(gene, config$ig_pattern),
                single_peptide = !is.na(n_seq) & n_seq <= 1)
modules <- membership |> filter(module != "grey") |> dplyr::count(module) |>
  arrange(dplyr::desc(n)) |> pull(module)

# z-scored expression (per protein across samples) for sub-scores / heatmaps
z <- t(scale(t(expr)))

# --- 2: Composition ----------------------------------------------------------
ora <- rd$ora_table
top_term <- ora |>
  group_by(module) |>
  arrange(p.adjust, pvalue, .by_group = TRUE) |>
  slice_head(n = 1) |>
  ungroup() |>
  transmute(module, top_term = Description, top_padj = p.adjust,
            term_genes = str_split(geneID, "/"))

var_expl <- map_dfr(modules, \(m) {
  prot <- membership$protein[membership$module == m]
  pc <- prcomp(t(expr[prot, , drop = FALSE]), scale. = TRUE)
  tibble(module = m, var_explained = pc$sdev[1]^2 / sum(pc$sdev^2))
})

composition <- membership |>
  filter(module %in% modules) |>
  group_by(module) |>
  arrange(dplyr::desc(kME), .by_group = TRUE) |>
  summarise(
    n_proteins     = n(),
    n_ig           = sum(is_ig),
    ig_share       = mean(is_ig),
    ig_share_hubs  = mean(head(is_ig, config$n_hubs)),
    single_pep_share = mean(single_peptide),
    hubs           = paste(head(gene, config$n_hubs), collapse = ", "),
    .groups = "drop") |>
  left_join(var_expl, by = "module") |>
  left_join(top_term, by = "module") |>
  dplyr::mutate(
    term_enriched = !is.na(top_padj) & top_padj < config$ora_padj,
    term_kme_median = map2_dbl(module, term_genes, \(m, g)
      stats::median(membership$kME[membership$module == m & membership$gene %in% g])),
    module_kme_median = map_dbl(module, \(m) stats::median(membership$kME[membership$module == m])),
    label_describes_hubs = term_enriched & term_kme_median >= module_kme_median,
    ig_flag = ig_share > config$ig_flag_share | ig_share_hubs >= 0.5
  ) |>
  dplyr::select(-term_genes)

# --- 3: Score definitions (eigengene + sub-scores) ---------------------------
mean_z <- function(prot) if (length(prot) < 3) rep(NA_real_, ncol(z)) else colMeans(z[prot, , drop = FALSE])

scores <- map_dfr(modules, \(m) {
  mem   <- membership |> filter(module == m)
  terms <- top_term$term_genes[top_term$module == m]
  term_g <- if (length(terms)) terms[[1]] else character(0)
  q75   <- stats::quantile(mem$kME, 0.75)
  sets  <- list(
    "Eigengene"             = NULL,
    "All members (mean z)"  = mem$protein,
    "Ig members"            = mem$protein[mem$is_ig],
    "Non-Ig members"        = mem$protein[!mem$is_ig],
    "Top GO:BP term members"= mem$protein[mem$gene %in% term_g],
    "Top-kME quartile"      = mem$protein[mem$kME >= q75],
    "Non-Ig, >= 2 peptides" = mem$protein[!mem$is_ig & !mem$single_peptide],
    "Single-peptide members"= mem$protein[mem$single_peptide]
  )
  imap_dfr(sets, \(prot, nm) {
    val <- if (nm == "Eigengene") rd$MEs[samples, m] else mean_z(prot)
    tibble(module = m, score = nm, n_prot = if (nm == "Eigengene") nrow(mem) else length(prot),
           sample_id = samples, value = val)
  })
}) |>
  filter(!is.na(value)) |>
  left_join(meta |> dplyr::select(sample_id, pid, group), by = "sample_id")
SCORE_LEVELS <- c("Eigengene", "All members (mean z)", "Ig members", "Non-Ig members",
                  "Non-Ig, >= 2 peptides", "Single-peptide members",
                  "Top GO:BP term members", "Top-kME quartile")

# --- 4: Group tests (one function, every method) -----------------------------
test_contrast <- function(df, cn) {
  lv <- config$contrasts[[cn]]
  d  <- df |> filter(group %in% lv)
  if (cn %in% config$paired_contrasts) {
    w <- d |> dplyr::select(pid, group, value) |>
      distinct(pid, group, .keep_all = TRUE) |>
      pivot_wider(names_from = group, values_from = value) |>
      filter(!is.na(.data[[lv[["from"]]]]), !is.na(.data[[lv[["to"]]]]))
    dd <- w[[lv[["to"]]]] - w[[lv[["from"]]]]
    nz <- dd[dd != 0]; rk <- rank(abs(nz))
    tibble(n_from = nrow(w), n_to = nrow(w), paired = TRUE,
           auc = mean(dd > 0) + 0.5 * mean(dd == 0),
           auc_rank = if (length(nz)) sum(rk[nz > 0]) / sum(rk) else 0.5,
           p_rank = suppressWarnings(stats::wilcox.test(dd, mu = 0)$p.value),
           diff = stats::median(dd))
  } else {
    case <- d$group == lv[["to"]]
    r <- pROC::roc(case, d$value, levels = c(FALSE, TRUE), direction = "<", quiet = TRUE)
    tibble(n_from = sum(!case), n_to = sum(case), paired = FALSE,
           auc = as.numeric(r$auc), auc_rank = NA_real_,
           p_rank = suppressWarnings(stats::wilcox.test(d$value[case], d$value[!case])$p.value),
           diff = stats::median(d$value[case]) - stats::median(d$value[!case]))
  }
}

lmer_contrasts <- function(df) {
  fit <- suppressMessages(lmerTest::lmer(value ~ group + (1 | pid), data = df))
  em  <- emmeans::emmeans(fit, ~ group)
  map_dfr(names(config$contrasts), \(cn) {
    lv <- config$contrasts[[cn]]
    w  <- setNames(rep(0, nlevels(df$group)), levels(df$group))
    w[lv[["to"]]] <- 1; w[lv[["from"]]] <- -1
    raw <- summary(emmeans::contrast(em, list(c = w), adjust = "none"))
    tibble(contrast = cn, lmer_est = raw$estimate, lmer_p_raw = raw$p.value)
  }) |>
    # Tukey p as in 04_wgcna_plasma.R (all pairwise among the 3 groups)
    left_join(
      summary(pairs(em, adjust = "tukey")) |> as_tibble() |>
        dplyr::mutate(contrast = map_chr(as.character(contrast), \(s) {
          g <- str_split_1(s, " - ")
          hit <- names(config$contrasts)[map_lgl(config$contrasts, \(lv) setequal(lv, g))]
          if (length(hit)) hit else NA_character_
        })) |>
        filter(!is.na(contrast)) |>
        transmute(contrast, lmer_p_tukey = p.value),
      by = "contrast")
}

group_tests <- scores |>
  group_by(module, score) |>
  group_modify(\(df, key) {
    lm_res <- lmer_contrasts(df)
    map_dfr(names(config$contrasts), \(cn) test_contrast(df, cn) |> dplyr::mutate(contrast = cn)) |>
      left_join(lm_res, by = "contrast")
  }) |>
  ungroup() |>
  left_join(scores |> distinct(module, score, n_prot), by = c("module", "score")) |>
  dplyr::mutate(score = factor(score, levels = SCORE_LEVELS)) |>
  group_by(score, contrast) |>
  dplyr::mutate(fdr_rank = p.adjust(p_rank, "BH")) |>   # BH across modules
  ungroup()

# --- 5: fry on whole modules and on sub-sets ---------------------------------
group_f <- factor(meta$group, levels = names(GROUP_LABELS))
design  <- model.matrix(~ 0 + group_f); colnames(design) <- levels(group_f)
corfit  <- limma::duplicateCorrelation(expr, design, block = meta$pid)
fit     <- limma::lmFit(expr, design, block = meta$pid, correlation = corfit$consensus.correlation)
cmat    <- limma::makeContrasts(contrasts = map_chr(config$contrasts, \(lv) paste0(lv[["to"]], " - ", lv[["from"]])),
                                levels = design)
colnames(cmat) <- names(config$contrasts)
fit2 <- limma::eBayes(limma::contrasts.fit(fit, cmat))

subset_sets <- scores |> distinct(module, score) |> filter(score != "Eigengene") |>
  dplyr::mutate(prot = map2(module, score, \(m, s) {
    mem <- membership |> filter(module == m)
    terms <- top_term$term_genes[top_term$module == m]
    term_g <- if (length(terms)) terms[[1]] else character(0)
    switch(as.character(s),
           "All members (mean z)"   = mem$protein,
           "Ig members"             = mem$protein[mem$is_ig],
           "Non-Ig members"         = mem$protein[!mem$is_ig],
           "Top GO:BP term members" = mem$protein[mem$gene %in% term_g],
           "Top-kME quartile"       = mem$protein[mem$kME >= stats::quantile(mem$kME, 0.75)],
           "Non-Ig, >= 2 peptides"  = mem$protein[!mem$is_ig & !mem$single_peptide],
           "Single-peptide members" = mem$protein[mem$single_peptide])
  })) |>
  filter(lengths(prot) >= 3)

fry_tbl <- map_dfr(names(config$contrasts), \(cn) {
  idx <- limma::ids2indices(setNames(subset_sets$prot, paste(subset_sets$module, subset_sets$score, sep = "||")),
                            rownames(expr))
  res <- limma::fry(expr, index = idx, design = design, contrast = cmat[, cn],
                    block = meta$pid, correlation = corfit$consensus.correlation)
  as_tibble(res, rownames = "id") |>
    separate(id, c("module", "score"), sep = "\\|\\|") |>
    transmute(module, score, contrast = cn, fry_dir = Direction, fry_p = PValue)
}) |>
  group_by(score, contrast) |>
  dplyr::mutate(fry_fdr = p.adjust(fry_p, "BH")) |>
  ungroup() |>
  dplyr::mutate(score = factor(score, levels = SCORE_LEVELS))

# MM-GS: kME vs protein t in each contrast (as 04 section 6e, recomputed here)
gs <- map_dfr(names(config$contrasts), \(cn)
  tibble(protein = rownames(fit2), contrast = cn, gs_t = fit2$t[, cn], logFC = fit2$coefficients[, cn]))
mm_gs_pts <- membership |> filter(module %in% modules) |> inner_join(gs, by = "protein", relationship = "many-to-many")
mm_gs <- mm_gs_pts |>
  group_by(module, contrast) |>
  summarise(mmgs_r = stats::cor(kME, gs_t),
            mmgs_p = stats::cor.test(kME, gs_t)$p.value,
            mean_member_t = mean(gs_t), .groups = "drop") |>
  dplyr::mutate(mmgs_fdr = p.adjust(mmgs_p, "BH"))

# --- 6: Robustness -----------------------------------------------------------
eig <- scores |> filter(score == "Eigengene")

# leave-one-out AUC (unpaired contrasts)
loo <- eig |>
  group_by(module) |>
  group_modify(\(df, key) {
    map_dfr(setdiff(names(config$contrasts), config$paired_contrasts), \(cn) {
      lv <- config$contrasts[[cn]]
      d  <- df |> filter(group %in% lv)
      map_dfr(seq_len(nrow(d)), \(i) {
        di <- d[-i, ]; case <- di$group == lv[["to"]]
        tibble(contrast = cn, dropped = d$sample_id[i],
               auc = as.numeric(pROC::auc(pROC::roc(case, di$value, levels = c(FALSE, TRUE),
                                                     direction = "<", quiet = TRUE))))
      })
    })
  }) |> ungroup()
loo_sum <- loo |>
  group_by(module, contrast) |>
  summarise(loo_auc_min = min(auc), loo_auc_max = max(auc),
            most_influential = dropped[which.max(abs(auc - stats::median(auc)))], .groups = "drop")

# covariate adjustment: value ~ group + covariate on the two groups of the contrast
cov_adj <- eig |>
  left_join(meta |> dplyr::select(sample_id, all_of(unname(config$covariates))), by = "sample_id") |>
  group_by(module) |>
  group_modify(\(df, key) {
    map_dfr(setdiff(names(config$contrasts), config$paired_contrasts), \(cn) {
      lv <- config$contrasts[[cn]]
      d  <- df |> filter(group %in% lv) |> dplyr::mutate(case = as.numeric(group == lv[["to"]]))
      base <- summary(stats::lm(value ~ case, data = d))$coefficients["case", ]
      bind_rows(
        tibble(contrast = cn, adjustment = "none", est = base[1], p = base[4]),
        imap_dfr(config$covariates, \(col, nm) {
          dd <- d |> filter(!is.na(.data[[col]]))
          if (n_distinct(dd[[col]]) < 2) return(NULL)
          cf <- summary(stats::lm(stats::reformulate(c("case", col), "value"), data = dd))$coefficients
          tibble(contrast = cn, adjustment = nm, est = cf["case", 1], p = cf["case", 4])
        })
      )
    })
  }) |> ungroup()
cov_sum <- cov_adj |>
  group_by(module, contrast) |>
  summarise(lm_p_unadj = p[adjustment == "none"],
            lm_p_worst_adj = max(p[adjustment != "none"]),
            worst_covariate = adjustment[adjustment != "none"][which.max(p[adjustment != "none"])],
            est_change_pct = 100 * max(abs(est[adjustment != "none"] - est[adjustment == "none"])) /
              abs(est[adjustment == "none"]),
            .groups = "drop")

# covariate associations with the eigengene itself (all samples, one row per subject's T1 for CTL/CRC)
cov_assoc <- eig |>
  left_join(meta |> dplyr::select(sample_id, all_of(unname(config$covariates))), by = "sample_id") |>
  filter(group %in% c("CTL_T1", "CRC_T1")) |>
  group_by(module) |>
  group_modify(\(df, key) imap_dfr(config$covariates, \(col, nm) {
    x <- df[[col]]
    if (is.character(x) || is.factor(x)) {
      p <- suppressWarnings(stats::wilcox.test(df$value ~ x)$p.value); r <- NA_real_
    } else {
      ct <- suppressWarnings(stats::cor.test(df$value, x, method = "spearman")); r <- unname(ct$estimate); p <- ct$p.value
    }
    tibble(covariate = nm, spearman_r = r, p = p)
  })) |> ungroup()

# --- 7: Checklist ------------------------------------------------------------
main <- group_tests |> filter(score == "Eigengene") |>
  left_join(fry_tbl |> filter(score == "All members (mean z)") |> dplyr::select(module, contrast, fry_dir, fry_p, fry_fdr),
            by = c("module", "contrast")) |>
  left_join(mm_gs, by = c("module", "contrast")) |>
  left_join(loo_sum, by = c("module", "contrast")) |>
  left_join(cov_sum, by = c("module", "contrast")) |>
  left_join(composition |> dplyr::select(module, ig_flag, label_describes_hubs, top_term, term_enriched),
            by = "module") |>
  dplyr::mutate(
    dir_up = auc > 0.5,
    chk_auc      = fdr_rank < config$sig,
    chk_lmer     = lmer_p_raw < config$sig,
    chk_fry      = fry_fdr < config$sig & ((fry_dir == "Up") == dir_up),
    chk_mmgs     = mmgs_p < config$sig & sign(mmgs_r) == if_else(dir_up, 1, -1),
    chk_loo      = if_else(paired, NA,
                           if_else(dir_up, loo_auc_min >= 0.5 + config$loo_auc_margin,
                                   loo_auc_max <= 0.5 - config$loo_auc_margin)),
    chk_covar    = if_else(paired, NA, lm_p_worst_adj < config$sig),
    chk_not_ig   = !ig_flag,
    chk_label    = label_describes_hubs
  )
CHECKS <- c(chk_auc = "AUC / rank test FDR < 0.05",
            chk_lmer = "Mixed model, unadjusted p < 0.05",
            chk_fry = "fry (all members) FDR < 0.05, same direction",
            chk_mmgs = "MM-GS: hubs carry the effect",
            chk_loo = "Leave-one-out AUC stays clear of 0.5",
            chk_covar = "Survives age / sex / BMI / fat % adjustment",
            chk_not_ig = "Not an immunoglobulin-dominated module",
            chk_label = "Top GO term describes the hub proteins")

main <- main |>
  dplyr::mutate(n_pass = rowSums(across(all_of(names(CHECKS)), \(x) coalesce(x, FALSE))),
                n_checks = rowSums(across(all_of(names(CHECKS)), \(x) !is.na(x))))

write_note <- function(r) {
  cn <- CONTRAST_LABELS[[r$contrast]]
  dir <- if (r$auc > 0.5) "higher" else "lower"
  parts <- c(sprintf("%s, %s: eigengene %s (AUC %.2f, rank FDR %.3f; lmer p %.3f raw / %.3f Tukey; fry FDR %.3f; MM-GS r %.2f).",
                     r$module, cn, dir, r$auc, r$fdr_rank, r$lmer_p_raw,
                     coalesce(r$lmer_p_tukey, NA_real_), r$fry_fdr, r$mmgs_r),
             sprintf("Passes %d of %d checks.", r$n_pass, r$n_checks))
  if (isTRUE(r$chk_auc) && !isTRUE(r$chk_mmgs))
    parts <- c(parts, "Eigengene differs but the module's hubs do not carry the contrast (MM-GS) -- the shift is not a coherent module-wide effect; see the driver page.")
  if (isTRUE(r$chk_auc)) {
    sub <- group_tests |>
      filter(module == r$module, contrast == r$contrast,
             !score %in% c("Eigengene", "All members (mean z)")) |>
      dplyr::mutate(strength = abs(auc - 0.5)) |> arrange(dplyr::desc(strength))
    carried <- sub |> filter(p_rank < config$sig)
    parts <- c(parts, paste0("Driver check (sub-score AUCs): ",
                             paste(sprintf("%s %.2f%s", sub$score, sub$auc, if_else(sub$p_rank < config$sig, "*", "")),
                                   collapse = "; "), "."))
    if (nrow(carried) == 0)
      parts <- c(parts, "No single subset carries it on its own -- a diffuse shift.")
  }
  if (isTRUE(r$ig_flag) && isTRUE(r$chk_auc))
    parts <- c(parts, "Hubs are immunoglobulins, so the eigengene's main axis is total Ig (antibody repertoire; also depletion efficiency if plasma was depleted) -- check above whether the Ig subset or other members carry this contrast before naming the module.")
  if (isFALSE(r$chk_label) && isTRUE(r$term_enriched))
    parts <- c(parts, sprintf("GO label '%s' comes from peripheral (low-kME) members; do not use it to name the eigengene.", r$top_term))
  if (isFALSE(r$chk_covar) && isTRUE(r$lm_p_unadj < config$sig))
    parts <- c(parts, sprintf("Loses significance after adjusting for %s.", r$worst_covariate))
  if (isFALSE(r$chk_loo) && isTRUE(r$chk_auc))
    parts <- c(parts, sprintf("AUC unstable to dropping one sample (range %.2f-%.2f; most influential %s).",
                              r$loo_auc_min, r$loo_auc_max, r$most_influential))
  paste(parts, collapse = " ")
}
notes <- main |>
  arrange(factor(module, levels = modules), factor(contrast, levels = names(config$contrasts))) |>
  (\(df) dplyr::mutate(df, note = map_chr(seq_len(nrow(df)), \(i) write_note(df[i, ]))))() |>
  dplyr::select(module, contrast, n_pass, n_checks, note)

# --- 8: Figures --------------------------------------------------------------
tidytext_reorder <- function(x, by, within) {   # reorder within facets (tidytext-style)
  new <- paste(x, within, sep = "___")
  stats::reorder(new, by)
}
mod_cols <- setNames(modules, modules)
base_th  <- theme_cr(base_size = 9, title_hjust = 0) +
  theme(axis.text = element_text(colour = "black"),
        plot.subtitle = element_text(colour = colors$gray_dark, face = "plain", size = 8))

# (1) checklist heatmap
chk_long <- main |>
  dplyr::select(module, contrast, all_of(names(CHECKS)), n_pass, n_checks) |>
  pivot_longer(all_of(names(CHECKS)), names_to = "check", values_to = "pass") |>
  dplyr::mutate(check = factor(CHECKS[check], levels = rev(CHECKS)),
                col = paste0(module, "\n", str_replace(CONTRAST_LABELS[contrast], " vs ", "\nvs "),
                             "\n", n_pass, "/", n_checks),
                col = factor(col, levels = unique(col[order(factor(module, levels = modules),
                                                            factor(contrast, levels = names(config$contrasts)))])),
                fill = case_when(is.na(pass) ~ "n/a", pass ~ "Pass", TRUE ~ "Fail"))
p_check <- ggplot(chk_long, aes(col, check, fill = fill)) +
  geom_tile(colour = "white", linewidth = 0.8) +
  geom_text(aes(label = case_when(fill == "Pass" ~ "yes", fill == "Fail" ~ "no", TRUE ~ "")),
            size = 2.6, colour = "white", fontface = "bold") +
  scale_fill_manual(values = c(Pass = colors$green, Fail = colors$red_light, "n/a" = "grey90"), name = NULL) +
  scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL, title = "Evidence checklist: plasma WGCNA modules",
       subtitle = "Eigengene per module x contrast (column label: checks passed). Training is paired, so LOO / covariate checks are n/a.") +
  base_th + theme(axis.text.x.top = element_text(size = 7, lineheight = 0.9),
                  legend.position = "bottom", plot.margin = margin(6, 6, 4, 4))

# (2) composition table as a plot
comp_plot_df <- composition |>
  dplyr::mutate(module = factor(module, levels = rev(modules)),
                txt = sprintf("n = %d | var. expl. %.0f%% | Ig %d (%.0f%%; %.0f%% of top %d hubs) | single-peptide %.0f%%\nHubs: %s\nTop GO:BP: %s (FDR %s; median kME of its genes %.2f vs module %.2f)",
                              n_proteins, 100 * var_explained, n_ig, 100 * ig_share, 100 * ig_share_hubs, config$n_hubs,
                              100 * single_pep_share, str_trunc(hubs, 110), coalesce(top_term, "none"),
                              if_else(is.na(top_padj), "-", formatC(top_padj, format = "g", digits = 2)),
                              coalesce(term_kme_median, NA_real_), module_kme_median))
p_comp <- ggplot(comp_plot_df, aes(0, module)) +
  geom_point(aes(colour = I(as.character(module))), shape = 15, size = 6) +
  geom_text(aes(x = 0.03, label = txt), hjust = 0, size = 2.5, lineheight = 0.95) +
  scale_x_continuous(limits = c(-0.02, 1), expand = c(0, 0)) +
  labs(x = NULL, y = NULL, title = "Module composition",
       subtitle = "Does the GO label describe the hubs? Is the eigengene an immunoglobulin axis?") +
  base_th + theme(axis.text.x = element_blank(), axis.ticks = element_blank(),
                  axis.line = element_blank(), panel.grid = element_blank())

# (3) eigengene by group, paired lines
p_groups <- eig |>
  dplyr::mutate(module = factor(module, levels = modules)) |>
  ggplot(aes(group, value)) +
  geom_boxplot(aes(fill = I(as.character(module))), alpha = 0.35, outlier.shape = NA, width = 0.6) +
  geom_line(data = \(d) d |> filter(group != "CTL_T1") |> group_by(module, pid) |> filter(n() == 2),
            aes(group = pid), colour = "grey60", linewidth = 0.3) +
  geom_point(size = 1.4, colour = "grey20") +
  scale_x_discrete(labels = GROUP_LABELS) +
  facet_wrap(~ module, nrow = 1, scales = "free_y") +
  labs(x = NULL, y = "Eigengene", title = "Eigengenes by group",
       subtitle = "Lines join the same survivor before and after training") +
  base_th

# (4) drivers: AUC of each sub-score
drv <- group_tests |>
  left_join(fry_tbl |> dplyr::select(module, score, contrast, fry_fdr), by = c("module", "score", "contrast")) |>
  dplyr::mutate(module = factor(module, levels = modules),
                contrast = factor(CONTRAST_LABELS[contrast], levels = CONTRAST_LABELS),
                score = factor(score, levels = rev(SCORE_LEVELS)),
                sig = fdr_rank < config$sig)
p_drivers <- ggplot(drv, aes(auc, score)) +
  geom_vline(xintercept = 0.5, colour = "grey50", linewidth = 0.3) +
  geom_segment(aes(x = 0.5, xend = auc, yend = score, colour = I(as.character(module))), linewidth = 0.8) +
  geom_point(aes(fill = I(as.character(module)), shape = sig), size = 2.2, colour = "grey20") +
  geom_text(aes(label = paste0("n=", n_prot), x = if_else(auc >= 0.5, 0.02, 0.98),
                hjust = if_else(auc >= 0.5, 0, 1)), size = 2, colour = "grey40") +
  scale_shape_manual(values = c(`TRUE` = 21, `FALSE` = 1), labels = c(`TRUE` = "rank-test FDR < 0.05", `FALSE` = "n.s."), name = NULL) +
  scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) +
  facet_grid(module ~ contrast) +
  labs(x = "AUC (Training: paired AUC)", y = NULL, title = "What drives each module's group difference?",
       subtitle = "Same tests on the eigengene and on mean z-scores of member subsets. If 'Ig members' carries the AUC and 'Non-Ig' / 'Top GO term' do not, the effect is an Ig shift.") +
  base_th + theme(legend.position = "bottom", strip.text.y = element_text(angle = 0))

# (5) MM-GS scatter
p_mmgs <- mm_gs_pts |>
  dplyr::mutate(module = factor(module, levels = modules),
                contrast_lab = factor(CONTRAST_LABELS[contrast], levels = CONTRAST_LABELS),
                type = if_else(is_ig, "Immunoglobulin", "Other")) |>
  ggplot(aes(kME, gs_t)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_point(aes(shape = type, colour = I(as.character(module))), size = 1.3, alpha = 0.85) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "black", linewidth = 0.4) +
  geom_text(data = mm_gs |> dplyr::mutate(module = factor(module, levels = modules),
                                          contrast_lab = factor(CONTRAST_LABELS[contrast], levels = CONTRAST_LABELS)),
            aes(x = -Inf, y = Inf, label = sprintf("r = %.2f, p = %.2g", mmgs_r, mmgs_p)),
            hjust = -0.05, vjust = 1.3, size = 2.3, inherit.aes = FALSE) +
  scale_shape_manual(values = c(Immunoglobulin = 17, Other = 16), name = NULL) +
  facet_grid(module ~ contrast_lab, scales = "free") +
  labs(x = "Module membership (kME)", y = "Protein t (limma)", title = "Module membership vs gene significance",
       subtitle = "Positive slope = the most central proteins change most -> coherent module-level effect") +
  base_th + theme(legend.position = "bottom", strip.text.y = element_text(angle = 0))

# (6) member heatmaps (z-scores; samples by group, proteins by kME)
heat_df <- membership |>
  filter(module %in% modules) |>
  dplyr::mutate(row = paste0(gene, if_else(is_ig, " (Ig)", ""))) |>
  dplyr::select(module, protein, row, kME) |>
  inner_join(as_tibble(z, rownames = "protein") |> pivot_longer(-protein, names_to = "sample_id", values_to = "z"),
             by = "protein") |>
  left_join(meta |> dplyr::select(sample_id, group), by = "sample_id") |>
  left_join(eig |> dplyr::select(module, sample_id, me = value), by = c("module", "sample_id")) |>
  group_by(module) |>
  dplyr::mutate(row = factor(row, levels = unique(row[order(kME)])),
                sample_id = factor(sample_id, levels = unique(sample_id[order(group, me)]))) |>
  ungroup() |>
  dplyr::mutate(z = pmax(pmin(z, 2.5), -2.5))
heat_plots <- map(modules, \(m) {
  d <- heat_df |> filter(module == m)
  ggplot(d, aes(sample_id, row, fill = z)) +
    geom_tile() +
    scale_fill_gradient2(low = colors$blue, mid = "white", high = colors$red, limits = c(-2.5, 2.5), name = "z") +
    facet_grid(. ~ group, scales = "free_x", space = "free_x", labeller = as_labeller(GROUP_LABELS)) +
    labs(x = NULL, y = NULL, title = paste0(m, " module members (top = highest kME)"),
         subtitle = "Samples ordered by eigengene within group") +
    base_th + theme(axis.text.x = element_text(angle = 90, size = 5, vjust = 0.5, hjust = 1),
                    axis.text.y = element_text(size = if (n_distinct(d$row) > 40) 4 else 6),
                    panel.spacing = unit(2, "pt"))
})

# (6b) which members move most? top 15 by |t| per module, CTL contrasts + Training
top_members <- mm_gs_pts |>
  dplyr::mutate(type = case_when(is_ig ~ "Immunoglobulin", single_peptide ~ "Single peptide", TRUE ~ "Other")) |>
  group_by(module, contrast) |>
  slice_max(abs(gs_t), n = 15, with_ties = FALSE) |>
  ungroup()
member_plots <- map(modules, \(m) {
  d <- top_members |> filter(module == m) |>
    dplyr::mutate(contrast = factor(CONTRAST_LABELS[contrast], levels = CONTRAST_LABELS),
                  lab = tidytext_reorder(gene, gs_t, contrast))
  ggplot(d, aes(gs_t, lab, fill = type)) +
    geom_col(width = 0.7) +
    geom_vline(xintercept = 0, linewidth = 0.3) +
    geom_text(aes(x = 0, label = sprintf("kME %.2f", kME), hjust = if_else(gs_t >= 0, 1.1, -0.1)),
              size = 2, colour = "grey30") +
    scale_y_discrete(labels = \(x) str_remove(x, "___.*$")) +
    scale_fill_manual(values = c(Immunoglobulin = colors$purple, "Single peptide" = "grey70", Other = as.character(m)),
                      name = NULL) +
    facet_wrap(~ contrast, scales = "free_y") +
    labs(x = "Protein t (limma)", y = NULL, title = paste0(m, ": members that move most (top 15 by |t|)"),
         subtitle = "Grey = single-peptide identification; label = module membership") +
    base_th + theme(legend.position = "bottom", axis.text.y = element_text(size = 6))
})

# (7) robustness
p_loo <- loo |>
  dplyr::mutate(module = factor(module, levels = modules),
                contrast = factor(CONTRAST_LABELS[contrast], levels = CONTRAST_LABELS)) |>
  ggplot(aes(auc, module)) +
  geom_vline(xintercept = 0.5, colour = "grey50", linewidth = 0.3) +
  geom_jitter(aes(colour = I(as.character(module))), height = 0.15, width = 0, size = 1.3, alpha = 0.8) +
  geom_point(data = main |> filter(!paired) |> dplyr::mutate(module = factor(module, levels = modules),
                                                             contrast = factor(CONTRAST_LABELS[contrast], levels = CONTRAST_LABELS)),
             aes(auc, module), shape = 23, size = 3, fill = "black", inherit.aes = FALSE) +
  facet_wrap(~ contrast) + scale_x_continuous(limits = c(0, 1)) +
  labs(x = "AUC with one sample dropped", y = NULL, title = "Leave-one-out AUC", subtitle = "Diamond = full-data AUC") +
  base_th
p_cov <- cov_adj |>
  dplyr::mutate(module = factor(module, levels = rev(modules)),
                contrast = factor(CONTRAST_LABELS[contrast], levels = CONTRAST_LABELS),
                adjustment = factor(adjustment, levels = c("none", names(config$covariates)))) |>
  ggplot(aes(-log10(p), module, colour = adjustment)) +
  geom_vline(xintercept = -log10(0.05), linetype = "dashed", colour = "grey50") +
  geom_point(position = position_dodge(width = 0.6), size = 2) +
  facet_wrap(~ contrast) +
  labs(x = "-log10 p (group effect, lm)", y = NULL, colour = "Adjusted for",
       title = "Group effect with one covariate added", subtitle = "Dashed line = p 0.05") +
  base_th + theme(legend.position = "bottom")

# --- 9: Write report ---------------------------------------------------------
pdf_path <- rpt(paste0(config$out_stem, ".pdf"))
cairo_pdf(pdf_path, width = 11, height = 8.5, onefile = TRUE)
print(p_check)
print(p_comp / p_groups + plot_layout(heights = c(1.1, 1)))
print(p_drivers)
print(p_mmgs)
walk(heat_plots, print)
walk(member_plots, print)
print(p_loo / p_cov)
# notes page
note_txt <- paste(str_wrap(notes$note, 135), collapse = "\n\n")
print(ggplot() + annotate("text", x = 0, y = 1, label = note_txt, hjust = 0, vjust = 1, size = 2.7, lineheight = 0.95) +
        scale_x_continuous(limits = c(0, 1)) + scale_y_continuous(limits = c(0, 1)) +
        labs(title = "Auto-generated notes (check against the pages above)") + theme_void(base_size = 10) +
        theme(plot.margin = margin(10, 10, 10, 10)))
invisible(dev.off())

wb <- createWorkbook()
add <- function(nm, df) { addWorksheet(wb, nm); writeData(wb, nm, df) }
add("notes", notes)
add("checklist", main |> dplyr::select(module, contrast, n_pass, n_checks, all_of(names(CHECKS)),
                                      auc, auc_rank, p_rank, fdr_rank, lmer_est, lmer_p_raw, lmer_p_tukey,
                                      fry_dir, fry_p, fry_fdr, mmgs_r, mmgs_p, mean_member_t,
                                      loo_auc_min, loo_auc_max, most_influential,
                                      lm_p_unadj, lm_p_worst_adj, worst_covariate, est_change_pct))
add("composition", composition)
add("members", membership |> filter(module %in% modules) |>
      left_join(gs |> dplyr::select(protein, contrast, gs_t) |>
                  pivot_wider(names_from = contrast, values_from = gs_t, names_prefix = "t_"),
                by = "protein") |>
      arrange(factor(module, levels = modules), dplyr::desc(kME)))
add("group_tests_all_scores", group_tests)
add("fry_subsets", fry_tbl)
add("mm_gs", mm_gs)
add("loo_auc", loo)
add("covariate_adjusted", cov_adj)
add("covariate_assoc", cov_assoc)
add("README", tibble(Note = c(
  "Assessment of plasma WGCNA modules from 04_wgcna_plasma.R (report_data_plasma.rds); nothing is refit there.",
  "Unpaired contrasts (Cancer = CRC vs CTL, Residual = CRC+RET vs CTL): ROC AUC + Wilcoxon rank-sum. Training: paired AUC = share of survivors rising, auc_rank = W+/total (rank-weighted), signed-rank p.",
  "fdr_rank = BH across modules within score x contrast. lmer_p_raw = value ~ group + (1|pid), single contrast, no multiplicity adjustment; lmer_p_tukey = as reported by 04 (Tukey over the 3 pairwise contrasts).",
  "fry: limma ~0 + group, duplicateCorrelation on pid; BH across modules within score x contrast. MM-GS: Pearson r of kME with limma t across module members.",
  "Sub-scores = mean z (per-protein standardised) of: all members, Ig members (IGH/IGK/IGL/JCHAIN), non-Ig members, non-Ig with >= 2 peptides, single-peptide members (annotation n_seq <= 1), members carrying the module's top GO:BP term, top-kME quartile.",
  "members sheet: t_<contrast> = limma t for each member (same model as fry).",
  "Covariate check: lm(eigengene ~ group + covariate) on the two groups of the contrast, one covariate at a time (age, sex, pre BMI, pre fat %).",
  "Checklist thresholds: alpha 0.05; LOO AUC must stay >= 0.5 + 0.20 (or <= 0.30); Ig flag = > 25% of members or >= half of the top 10 hubs are immunoglobulins; label check = median kME of the GO term's genes >= module median kME.",
  paste("Generated by 05_module_assessment_plasma.R on", Sys.Date())
)))
saveWorkbook(wb, rpt(paste0(config$out_stem, ".xlsx")), overwrite = TRUE)

saveRDS(list(config = config, composition = composition, membership = membership, scores = scores,
             group_tests = group_tests, fry = fry_tbl, mm_gs = mm_gs, loo = loo, cov_adj = cov_adj,
             checklist = main, notes = notes),
        file.path(config$data_dir, paste0(config$out_stem, ".rds")))

message("\n", paste(notes$note, collapse = "\n\n"))

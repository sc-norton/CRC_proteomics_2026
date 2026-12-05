# =============================================================================
# 01_wgcna_blood_adjusted_muscle.R
# Sensitivity analysis: muscle WGCNA rebuilt on blood-adjusted protein data.
#
# WHY: in the primary muscle WGCNA (05_wgcna/a_scripts/muscle/04_wgcna_muscle.R)
# several module eigengenes track blood content almost perfectly (yellow
# r = 0.95, brown -0.84, turquoise 0.76 with blood_pct), and blood_pct itself
# separates CRC from CTL (CTL ~12% vs CRC ~39%; biopsy method). Their CRC vs
# CTL AUCs (0.97 / 0.07 / 0.96) therefore mostly reflect blood, and yellow's
# "proteasomal catabolic process" label comes from erythrocyte proteasome.
# limma/GSEA adjust for blood_pct; WGCNA did not.
#
# WHAT THIS DOES
#   1. Removes the blood_pct effect from every protein with
#      limma::removeBatchEffect(covariates = blood_pct, design = ~ cancer_time)
#      -- the blood slope is estimated WITHIN groups (group kept in the
#      design), so real group differences are not regressed away with it.
#   2. Rebuilds the network with the same settings as 04_wgcna_muscle.R
#      (signed, R^2 0.85, minModuleSize 30, mergeCutHeight 0.25, deepSplit 2).
#      New module colours are relabelled to the best-overlapping ORIGINAL
#      module (WGCNA::matchLabels), so "yellow" here ~ yellow there where they
#      overlap.
#   3. Assesses the adjusted modules:
#        a. overlap with the original modules
#        b. eigengene vs blood_pct, before (original modules, raw data) and
#           after (adjusted modules, adjusted data)
#        c. AUC, CRC vs CTL (Cancer) and CRC+RET vs CTL (Residual) -- same
#           definitions as 04_wgcna_muscle.R section 6f
#        d. training: per-subject delta ME (CRC_T2 - CRC_T1), signed-rank test
#        e. ME ~ cancer_time + (1 | pid), Kenward-Roger contrasts
#        f. hub proteins (top kME) and GO:BP ORA (same call as section 8)
#        g. ADJUSTMENT DIAGNOSTIC per module: the same proteins' eigengene on
#           RAW data -- its CRC vs CTL AUC, its blood slope fitted separately
#           in CTL and in CRC, and the CTL vs CRC difference among
#           blood-matched samples (overlap of the blood_pct ranges). Flags
#           modules whose CRC vs CTL direction FLIPS with adjustment, and
#           modules where the CTL and CRC blood slopes differ (the adjustment
#           uses one pooled slope, set mostly by the wide-range CRC samples).
#           When written: the adjusted proteasome module (yellow) went from
#           AUC 1.00 (raw) to 0.00 (adjusted), CTL slope ~half the CRC slope,
#           and blood-matched CRC samples were HIGHER than CTL -- i.e. its
#           direction is not identifiable from these data.
#   4. Writes the AUC / ORA / membership files in the SAME format as the
#      primary analysis, so fig_99_D_wgcna_module_auc.R can plot them.
#
# CAVEAT (report alongside any result): blood_pct barely overlaps between
# CTL (7-26%) and CRC (15-70%), so the within-group blood slope is applied
# outside the range where CTL were observed. The adjustment assumes that
# slope holds over the whole range; these data cannot check that. The
# Training contrast (same subjects, same method, blood ~39 vs ~40%) does not
# depend on the adjustment.
#
# Outputs: 99_sensitivity_analysis/b_reports/wgcna_blood_adjusted/
#          99_sensitivity_analysis/c_data/wgcna_blood_adjusted/
# =============================================================================

# ---- 0. Setup ----
# dplyr::select/count/first/desc/rename are namespaced on purpose:
# Bioconductor packages (BiocGenerics, S4Vectors, AnnotationDbi) mask them.
if (!require("pacman")) install.packages("pacman")
pacman::p_load(
  WGCNA, tidyverse, ggplot2, patchwork, writexl, readxl, rprojroot,
  lmerTest, emmeans, pROC
)
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
if (!requireNamespace("limma", quietly = TRUE)) BiocManager::install("limma")

options(stringsAsFactors = FALSE)
WGCNA::enableWGCNAThreads()

root <- rprojroot::find_rstudio_root_file()
source(file.path(root, "07_figures", "a_scripts", "00_theme.R"))  # colors, theme_cr()

# ---- 1. Config ----
config <- list(
  tissue          = "muscle",
  dalist_path     = file.path(root, "02_imputation", "c_data", "muscle", "muscle_imputed_dalist.RDS"),
  # primary (unadjusted) WGCNA outputs, for comparison
  orig_membership = file.path(root, "05_wgcna", "b_reports", "01_network", "module_membership_muscle.xlsx"),
  # protein -> gene symbol lookup (uniprot, gene columns)
  gene_map_xlsx   = file.path(root, "03_analysis", "c_data", "muscle", "limma", "limma_results_all_muscle_cv.xlsx"),
  group_col       = "cancer_time",
  group_levels    = c("CTL_T1", "CRC_T1", "CRC_T2"),
  subject_col     = "pid",
  blood_col       = "blood_pct",
  # network settings -- identical to 04_wgcna_muscle.R
  power_range       = c(1:10, seq(12, 30, 2)),
  r_squared         = 0.85,
  network_type      = "signed",
  tom_type          = "signed",
  min_module_size   = 30,
  merge_cut_height  = 0.25,
  deep_split        = 2,
  n_hubs            = 10,
  fdr_method        = "BH",
  run_ora           = TRUE,     # needs clusterProfiler + org.Hs.eg.db
  ora_pvalue_cutoff = 0.05,
  ora_qvalue_cutoff = 0.2,
  report_dir = file.path(root, "99_sensitivity_analysis", "b_reports", "wgcna_blood_adjusted"),
  data_dir   = file.path(root, "99_sensitivity_analysis", "c_data",    "wgcna_blood_adjusted")
)
dir.create(config$report_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(config$data_dir,   recursive = TRUE, showWarnings = FALSE)
rpt <- function(...) file.path(config$report_dir, ...)
dat <- function(...) file.path(config$data_dir, ...)

auc_contrasts <- list(
  Cancer   = c(ctrl = "CTL_T1", case = "CRC_T1"),
  Residual = c(ctrl = "CTL_T1", case = "CRC_T2")
)
contrast_labels <- c(Cancer = "CRC vs CTL", Residual = "CRC+RET vs CTL", Training = "CRC+RET vs CRC")

# ---- 2. Load data ----
dal <- readRDS(config$dalist_path)
expr_raw <- t(as.matrix(dal$data))             # samples x proteins
meta <- if ("sample_id" %in% colnames(dal$metadata)) as_tibble(dal$metadata) else
  as_tibble(dal$metadata, rownames = "sample_id")
stopifnot(identical(rownames(expr_raw), meta$sample_id))
stopifnot(sum(!is.finite(expr_raw)) == 0)

group <- factor(meta[[config$group_col]], levels = config$group_levels)
blood <- meta[[config$blood_col]]
pid   <- meta[[config$subject_col]]
if (anyNA(blood)) stop(config$blood_col, " has missing values -- removeBatchEffect needs it complete.")

gene_map <- read_excel(config$gene_map_xlsx, sheet = "Cancer") |>
  dplyr::select(uniprot, gene) |> distinct(uniprot, .keep_all = TRUE)
gene_of <- function(u) coalesce(gene_map$gene[match(u, gene_map$uniprot)], u)

# ---- 3. Blood adjustment ----
design_grp <- model.matrix(~ group)
expr_adj <- t(limma::removeBatchEffect(t(expr_raw), covariates = blood, design = design_grp))
saveRDS(expr_adj, dat("expr_blood_adjusted_muscle.RDS"))

blood_r <- tibble(
  protein  = colnames(expr_raw),
  r_raw    = as.numeric(stats::cor(expr_raw, blood)),
  r_adj    = as.numeric(stats::cor(expr_adj, blood)),
  # within-group check: correlation after removing group means
  r_adj_wg = as.numeric(stats::cor(resid(lm(expr_adj ~ group)), blood))
)
message(sprintf(
  "Protein-blood correlation: median |r| raw %.2f -> adjusted %.2f (within-group %.2f); |r| > 0.5: %d -> %d",
  median(abs(blood_r$r_raw)), median(abs(blood_r$r_adj)), median(abs(blood_r$r_adj_wg)),
  sum(abs(blood_r$r_raw) > 0.5), sum(abs(blood_r$r_adj) > 0.5)))
message(sprintf("blood_pct range: CTL %.1f-%.1f, CRC_T1 %.1f-%.1f, CRC_T2 %.1f-%.1f",
                min(blood[group == "CTL_T1"]), max(blood[group == "CTL_T1"]),
                min(blood[group == "CRC_T1"]), max(blood[group == "CRC_T1"]),
                min(blood[group == "CRC_T2"]), max(blood[group == "CRC_T2"])))

# ---- 4. Soft-threshold power ----
gsg <- goodSamplesGenes(expr_adj, verbose = 0)
stopifnot(gsg$allOK)

sft <- pickSoftThreshold(expr_adj, powerVector = config$power_range,
                         networkType = config$network_type, verbose = 0)
sft_df <- sft$fitIndices |> dplyr::mutate(scale_free_r2 = -sign(slope) * SFT.R.sq)
soft_power <- sft_df$Power[which(sft_df$scale_free_r2 >= config$r_squared)][1]
if (is.na(soft_power)) soft_power <- max(config$power_range)
message("Selected soft power (blood-adjusted): ", soft_power)

# ---- 5. Network construction (same settings as 04_wgcna_muscle.R) ----
# blockwiseModules() calls cor() internally and breaks if BiocGenerics' S4
# cor() is first on the search path -- point it at WGCNA's for this call.
cor <- WGCNA::cor
net <- blockwiseModules(
  expr_adj,
  power             = soft_power,
  networkType       = config$network_type,
  TOMType           = config$tom_type,
  minModuleSize     = config$min_module_size,
  mergeCutHeight    = config$merge_cut_height,
  deepSplit         = config$deep_split,
  numericLabels     = TRUE,
  saveTOMs          = FALSE,
  pamRespectsDendro = FALSE,
  verbose           = 0
)
cor <- stats::cor

orig_mm <- read_excel(config$orig_membership, sheet = 1)
orig_colors <- orig_mm$module[match(colnames(expr_adj), orig_mm$protein)]
if (anyNA(orig_colors)) stop("Original module membership doesn't cover all proteins -- check ", config$orig_membership)

# relabel new modules to the best-matching original colour where they overlap
adj_colors <- WGCNA::matchLabels(labels2colors(net$colors), orig_colors)[, 1]

module_membership <- tibble(protein = colnames(expr_adj), module = adj_colors)
mod_names <- module_membership |> dplyr::count(module) |> filter(module != "grey") |>
  arrange(dplyr::desc(n)) |> pull(module)
message("Adjusted modules: ", paste(sprintf("%s (%d)", mod_names,
        table(adj_colors)[mod_names]), collapse = ", "))

# ---- 6. Eigengenes ----
me_from <- function(x, colors) {
  me <- moduleEigengenes(x, colors = colors, excludeGrey = TRUE)$eigengenes
  colnames(me) <- sub("^ME", "", colnames(me))
  rownames(me) <- rownames(x)
  me
}
MEs_adj  <- me_from(expr_adj, adj_colors)[, mod_names, drop = FALSE]
MEs_orig <- me_from(expr_raw, orig_colors)               # original modules, raw data

me_long <- MEs_adj |>
  as_tibble(rownames = "sample_id") |>
  dplyr::mutate(group = group, pid = pid, blood = blood) |>
  pivot_longer(all_of(mod_names), names_to = "module", values_to = "eigengene")

# ---- 7a. Overlap with original modules ----
overlap <- table(adjusted = adj_colors, original = orig_colors)
overlap_long <- as_tibble(overlap, n = "n_proteins") |>
  group_by(adjusted) |> dplyr::mutate(pct_of_adjusted = 100 * n_proteins / sum(n_proteins)) |>
  ungroup()

# ---- 7b. Eigengene vs blood, before and after ----
# r_blood: across all samples (a real group difference also shows up here,
# because blood differs by group); r_blood_within: after removing group means
# -- this is what the adjustment targets and should be ~0 for adjusted modules
blood_cor <- bind_rows(
  tibble(module = colnames(MEs_orig), version = "Original (raw data)",
         r_blood        = as.numeric(stats::cor(MEs_orig, blood)),
         r_blood_within = as.numeric(stats::cor(resid(lm(as.matrix(MEs_orig) ~ group)), blood))),
  tibble(module = colnames(MEs_adj), version = "Blood-adjusted",
         r_blood        = as.numeric(stats::cor(MEs_adj, blood)),
         r_blood_within = as.numeric(stats::cor(resid(lm(as.matrix(MEs_adj) ~ group)), blood)))
)

# ---- 7c. AUC (same definitions as 04_wgcna_muscle.R 6f) ----
module_auc <- map_dfr(names(auc_contrasts), \(cn) {
  lv <- auc_contrasts[[cn]]
  map_dfr(mod_names, \(mod) {
    df <- me_long |>
      filter(module == mod, group %in% unname(lv)) |>
      dplyr::mutate(case = as.character(group) == lv[["case"]])
    r <- pROC::roc(df$case, df$eigengene, levels = c(FALSE, TRUE),
                   direction = "<", ci = TRUE, quiet = TRUE)
    tibble(module = mod, named_contrast = cn,
           n_ctrl = sum(!df$case), n_case = sum(df$case),
           auc = as.numeric(r$auc), ci_lo = r$ci[1], ci_hi = r$ci[3],
           p = stats::wilcox.test(eigengene ~ case, data = df)$p.value)
  })
}) |>
  group_by(named_contrast) |>
  dplyr::mutate(fdr = p.adjust(p, method = config$fdr_method)) |>
  ungroup() |>
  dplyr::mutate(sig = fdr < 0.05)

# ---- 7d. Training: per-subject delta ME ----
training_delta <- me_long |>
  filter(group %in% c("CRC_T1", "CRC_T2")) |>
  transmute(pid, module, time = as.character(group), eigengene) |>
  distinct(pid, module, time, .keep_all = TRUE) |>
  pivot_wider(names_from = time, values_from = eigengene) |>
  filter(!is.na(CRC_T1), !is.na(CRC_T2)) |>
  dplyr::mutate(delta = CRC_T2 - CRC_T1)

training_direction <- training_delta |>
  group_by(module) |>
  summarise(n_subjects = n(), n_up = sum(delta > 0), prop_up = n_up / n_subjects,
            median_delta = stats::median(delta),
            p = stats::wilcox.test(delta, mu = 0)$p.value, .groups = "drop") |>
  dplyr::mutate(fdr = p.adjust(p, method = config$fdr_method), sig = fdr < 0.05,
                named_contrast = "Training")

# ---- 7e. ME ~ group + (1 | pid), Kenward-Roger contrasts ----
emmeans::emm_options(msg.interaction = FALSE)
me_lmm <- map_dfr(mod_names, \(mod) {
  df <- me_long |> filter(module == mod)
  m  <- lmerTest::lmer(eigengene ~ group + (1 | pid), data = df)
  emm <- emmeans::emmeans(m, ~ group, lmer.df = "kenward-roger")
  as_tibble(summary(emmeans::contrast(emm, method = list(
    Cancer   = c(-1, 1, 0),
    Residual = c(-1, 0, 1),
    Training = c(0, -1, 1)
  ), adjust = "none"), infer = TRUE)) |>
    transmute(module = mod, named_contrast = as.character(contrast),
              estimate, SE, df, lower.CL, upper.CL, t.ratio, p.value,
              singular = lme4::isSingular(m))
}) |>
  group_by(named_contrast) |>
  dplyr::mutate(fdr = p.adjust(p.value, method = config$fdr_method)) |>
  ungroup()

# ---- 7f. Hub proteins ----
kME <- stats::cor(expr_adj, MEs_adj)
hub_proteins <- map_dfr(mod_names, \(mod) {
  members <- module_membership$protein[module_membership$module == mod]
  tibble(module = mod, protein = members, gene = gene_of(members),
         kME = kME[members, mod], r_blood_raw = blood_r$r_raw[match(members, blood_r$protein)]) |>
    arrange(dplyr::desc(kME)) |>
    slice_head(n = config$n_hubs)
})

# ---- 7g. Adjustment diagnostic ----
auc_simple <- function(score, case) {
  r <- rank(score); n1 <- sum(case); n0 <- sum(!case)
  (sum(r[case]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
MEs_adj_raw <- me_from(expr_raw, adj_colors)[, mod_names, drop = FALSE]   # same proteins, raw data
in_c  <- group %in% c("CTL_T1", "CRC_T1")
is_crc_t1 <- group[in_c] == "CRC_T1"
ovl_lo <- max(min(blood[group == "CTL_T1"]), min(blood[group == "CRC_T1"]))
ovl_hi <- min(max(blood[group == "CTL_T1"]), max(blood[group == "CRC_T1"]))
in_ovl <- in_c & blood >= ovl_lo & blood <= ovl_hi
message(sprintf("Blood-matched (overlap) zone %.1f-%.1f%%: %d CTL, %d CRC_T1 samples",
                ovl_lo, ovl_hi, sum(in_ovl & group == "CTL_T1"), sum(in_ovl & group == "CRC_T1")))

slope_in <- function(y, keep) {
  f <- if (n_distinct(group[keep]) > 1) lm(y[keep] ~ group[keep] + blood[keep]) else lm(y[keep] ~ blood[keep])
  cf <- summary(f)$coefficients; i <- nrow(cf)
  c(slope = unname(cf[i, 1]), p = unname(cf[i, 4]))
}
adjustment_diag <- map_dfr(mod_names, \(mod) {
  e_raw <- MEs_adj_raw[, mod]; e_adj <- MEs_adj[, mod]
  s_ctl <- slope_in(e_raw, group == "CTL_T1")
  s_crc <- slope_in(e_raw, group %in% c("CRC_T1", "CRC_T2"))
  auc_raw <- auc_simple(e_raw[in_c], is_crc_t1)
  auc_adj <- auc_simple(e_adj[in_c], is_crc_t1)
  tibble(
    module = mod,
    AUC_raw_CRCvCTL = auc_raw, AUC_adj_CRCvCTL = auc_adj,
    direction_flip  = abs(auc_raw - 0.5) > 0.2 & abs(auc_adj - 0.5) > 0.2 &
                      sign(auc_raw - 0.5) != sign(auc_adj - 0.5),
    blood_slope_CTL = s_ctl[["slope"]], p_slope_CTL = s_ctl[["p"]],
    blood_slope_CRC = s_crc[["slope"]], p_slope_CRC = s_crc[["p"]],
    slope_ratio_CTL_CRC = s_ctl[["slope"]] / s_crc[["slope"]],
    matched_n_CTL = sum(in_ovl & group == "CTL_T1"), matched_n_CRC = sum(in_ovl & group == "CRC_T1"),
    matched_raw_diff_CRCminusCTL = mean(e_raw[in_ovl & group == "CRC_T1"]) - mean(e_raw[in_ovl & group == "CTL_T1"])
  )
})

# ---- 8. ORA on adjusted modules (same call as 04_wgcna_muscle.R section 8) ----
ora_table <- NULL
if (config$run_ora) {
  if (!requireNamespace("clusterProfiler", quietly = TRUE)) BiocManager::install("clusterProfiler")
  if (!requireNamespace("org.Hs.eg.db", quietly = TRUE)) BiocManager::install("org.Hs.eg.db")
  id_map <- clusterProfiler::bitr(colnames(expr_adj), fromType = "UNIPROT", toType = "ENTREZID",
                                  OrgDb = org.Hs.eg.db::org.Hs.eg.db) |>
    distinct(UNIPROT, .keep_all = TRUE)
  universe_entrez <- id_map$ENTREZID

  ora_results <- map(set_names(mod_names), \(mod) {
    mod_entrez <- id_map |> filter(UNIPROT %in% module_membership$protein[module_membership$module == mod]) |>
      pull(ENTREZID)
    if (length(mod_entrez) < 5) return(NULL)
    clusterProfiler::enrichGO(
      gene = mod_entrez, universe = universe_entrez, OrgDb = org.Hs.eg.db::org.Hs.eg.db,
      ont = "BP", pAdjustMethod = config$fdr_method,
      pvalueCutoff = config$ora_pvalue_cutoff, qvalueCutoff = config$ora_qvalue_cutoff,
      readable = TRUE
    )
  }) |> compact()

  ora_table <- imap_dfr(ora_results, ~ as_tibble(.x@result) |> dplyr::mutate(module = .y))
  write_xlsx(c(list(all_modules = ora_table),
               set_names(map(ora_results, ~ as_tibble(.x@result)), names(ora_results))),
             rpt("module_ora_muscle_bloodadj.xlsx"))
}

top_term <- if (!is.null(ora_table) && nrow(ora_table) > 0) {
  ora_table |> group_by(module) |>
    arrange(p.adjust, pvalue, dplyr::desc(Count), .by_group = TRUE) |>
    slice_head(n = 1) |> ungroup() |>
    transmute(module, top_GO_BP = Description, top_padj = p.adjust)
} else tibble(module = character(), top_GO_BP = character(), top_padj = numeric())

# ---- 9. Summary table + files ----
module_summary <- tibble(module = mod_names,
                         n_proteins = as.integer(table(adj_colors)[mod_names])) |>
  left_join(overlap_long |> group_by(adjusted) |> slice_max(n_proteins, n = 1, with_ties = FALSE) |>
              ungroup() |>
              transmute(module = adjusted, main_original = original,
                        pct_from_main_original = round(pct_of_adjusted)), by = "module") |>
  left_join(blood_cor |> filter(version == "Blood-adjusted") |>
              transmute(module, r_blood = round(r_blood, 2),
                        r_blood_within = round(r_blood_within, 2)), by = "module") |>
  left_join(module_auc |> filter(named_contrast == "Cancer") |>
              transmute(module, AUC_CRCvCTL = round(auc, 2), fdr_CRCvCTL = signif(fdr, 2)), by = "module") |>
  left_join(module_auc |> filter(named_contrast == "Residual") |>
              transmute(module, AUC_CRCRETvCTL = round(auc, 2), fdr_CRCRETvCTL = signif(fdr, 2)), by = "module") |>
  left_join(training_direction |>
              transmute(module, training_prop_up = round(prop_up, 2), fdr_training = signif(fdr, 2)), by = "module") |>
  left_join(adjustment_diag |>
              transmute(module, AUC_raw_CRCvCTL = round(AUC_raw_CRCvCTL, 2), direction_flip,
                        slope_ratio_CTL_CRC = round(slope_ratio_CTL_CRC, 2),
                        matched_raw_diff_CRCminusCTL = round(matched_raw_diff_CRCminusCTL, 2)),
            by = "module") |>
  left_join(top_term, by = "module")

# module_membership / module_auc / module_ora use the same file + sheet
# layout as the primary analysis (fig_99_D_wgcna_module_auc.R can read them)
write_xlsx(list(module_membership = module_membership), rpt("module_membership_muscle_bloodadj.xlsx"))
write_xlsx(list(module_auc = module_auc, training_direction = training_direction),
           rpt("module_auc_muscle_bloodadj.xlsx"))
write_xlsx(list(
  module_summary     = module_summary,
  overlap_with_orig  = overlap_long |> filter(n_proteins > 0) |> arrange(adjusted, dplyr::desc(n_proteins)),
  blood_correlation  = blood_cor,
  module_auc         = module_auc,
  training_direction = training_direction,
  lmm_contrasts      = me_lmm,
  adjustment_diag    = adjustment_diag,
  hub_proteins       = hub_proteins,
  protein_blood_r    = blood_r |> dplyr::mutate(gene = gene_of(protein), .after = protein),
  soft_threshold     = sft_df,
  README = tibble(Note = c(
    "Muscle WGCNA rebuilt on blood-adjusted data: limma::removeBatchEffect(covariates = blood_pct, design = ~ cancer_time).",
    sprintf("Soft power %d; signed network; minModuleSize %d; mergeCutHeight %.2f; deepSplit %d (as 04_wgcna_muscle.R).",
            soft_power, config$min_module_size, config$merge_cut_height, config$deep_split),
    "Module colours relabelled to best-matching original module (WGCNA::matchLabels).",
    "AUC: >0.5 = higher in case group; DeLong 95% CI; Wilcoxon p, BH within contrast. Training: signed-rank on per-subject delta ME.",
    "lmm_contrasts: eigengene ~ cancer_time + (1 | pid), Kenward-Roger df.",
    "adjustment_diag: same proteins' eigengene on RAW data -- AUC raw vs adjusted (direction_flip = both clearly away from 0.5 and opposite), blood slope fitted within CTL and within CRC (ratio << 1 or >> 1 = one pooled slope fits poorly), and raw CRC - CTL difference among blood-matched samples.",
    "r_blood_within = eigengene vs blood after removing group means (~0 if adjustment worked); r_blood (all samples) also contains any true group difference because blood differs by group.",
    "CAVEAT: blood_pct barely overlaps between CTL and CRC; the adjustment extrapolates the within-group blood slope. Training contrast does not depend on it.",
    paste("Generated by 01_wgcna_blood_adjusted_muscle.R on", Sys.Date())
  ))
), rpt("wgcna_blood_adjusted_muscle_summary.xlsx"))

# ---- 10. Figures ----
mod_fill <- set_names(mod_names, mod_names)   # WGCNA colour names are R colours

# (a) overlap: adjusted (rows) x original (cols), % of each adjusted module
p_overlap <- overlap_long |>
  filter(adjusted != "grey") |>
  dplyr::mutate(adjusted = factor(adjusted, levels = rev(mod_names)),
                original = factor(original, levels = c(setdiff(unique(orig_colors), "grey") |>
                                                         (\(x) x[order(-table(orig_colors)[x])])(), "grey"))) |>
  ggplot(aes(original, adjusted, fill = pct_of_adjusted)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = ifelse(n_proteins > 0, n_proteins, "")), size = 3) +
  scale_fill_gradient(low = "white", high = colors$blue_dark, limits = c(0, 100), name = "% of\nadjusted\nmodule") +
  labs(x = "Original module (unadjusted)", y = "Blood-adjusted module",
       title = "Module overlap (protein counts)") +
  theme_cr(base_size = 10, title_hjust = 0) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "right")

# (b) eigengene-blood correlation before / after
p_blood <- blood_cor |>
  filter(module != "grey") |>
  dplyr::mutate(version = factor(version, levels = c("Original (raw data)", "Blood-adjusted"))) |>
  ggplot(aes(x = r_blood, y = reorder(module, abs(r_blood)), fill = module)) +
  geom_col(colour = "grey20", linewidth = 0.25) +
  geom_vline(xintercept = 0, linewidth = 0.4) +
  scale_fill_identity() +
  scale_x_continuous(limits = c(-1, 1)) +
  facet_wrap(~ version, ncol = 2, scales = "free_y") +
  labs(x = "Correlation of module eigengene with blood_pct", y = NULL,
       title = "Blood signal in module eigengenes") +
  theme_cr(base_size = 10, title_hjust = 0)

# (c) AUC forest (Cancer, Residual) | training delta
auc_plot <- module_auc |>
  dplyr::mutate(module = factor(module, levels = rev(mod_names)),
                contrast = factor(contrast_labels[named_contrast], levels = contrast_labels[1:2]))
p_auc <- ggplot(auc_plot, aes(x = auc, y = module)) +
  geom_vline(xintercept = 0.5, linetype = "dashed", colour = "grey50") +
  geom_errorbarh(aes(xmin = ci_lo, xmax = ci_hi), height = 0.2, colour = "grey30") +
  geom_point(aes(fill = as.character(module), shape = sig), size = 3, colour = "black") +
  scale_fill_identity() +
  scale_shape_manual(values = c(`TRUE` = 23, `FALSE` = 21), labels = c(`TRUE` = "FDR < 0.05", `FALSE` = "n.s."),
                     name = NULL) +
  scale_x_continuous(limits = c(0, 1)) +
  facet_wrap(~ contrast) +
  labs(x = "AUC (95% DeLong CI); > 0.5 = higher in CRC", y = NULL,
       title = "Eigengene discrimination, blood-adjusted modules") +
  theme_cr(base_size = 10, title_hjust = 0)

p_train <- training_delta |>
  dplyr::mutate(module = factor(module, levels = rev(mod_names))) |>
  ggplot(aes(x = delta, y = module)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_boxplot(aes(fill = as.character(module)), outlier.shape = NA, width = 0.6, alpha = 0.6) +
  geom_jitter(height = 0.12, width = 0, size = 1, alpha = 0.7) +
  scale_fill_identity() +
  labs(x = "Delta eigengene (CRC+RET - CRC)", y = NULL, title = "Training (per subject)") +
  theme_cr(base_size = 10, title_hjust = 0)

# (d) eigengene by group
p_group <- me_long |>
  dplyr::mutate(module = factor(module, levels = mod_names)) |>
  ggplot(aes(x = group, y = eigengene, fill = as.character(module))) +
  geom_boxplot(outlier.shape = NA, alpha = 0.6) +
  geom_line(data = ~ filter(.x, group != "CTL_T1"), aes(group = pid), colour = "grey60", linewidth = 0.3) +
  geom_point(size = 0.9) +
  scale_fill_identity() +
  facet_wrap(~ module, nrow = 1) +
  labs(x = NULL, y = "Module eigengene", title = "Blood-adjusted module eigengenes by group") +
  theme_cr(base_size = 9, title_hjust = 0) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# (e) adjustment diagnostic: raw eigengene of each adjusted module vs blood,
# per-group fits; shaded = blood-matched zone
diag_long <- MEs_adj_raw |>
  as_tibble(rownames = "sample_id") |>
  dplyr::mutate(group = group, blood = blood) |>
  pivot_longer(all_of(mod_names), names_to = "module", values_to = "eigengene_raw") |>
  dplyr::mutate(module = factor(module, levels = mod_names),
                grp2 = if_else(group == "CTL_T1", "CTL", "CRC (T1 + T2)"))
flip_lab <- adjustment_diag |>
  dplyr::mutate(module = factor(module, levels = mod_names),
                lab = sprintf("AUC raw %.2f -> adj %.2f\nslope CTL/CRC %.2f%s",
                              AUC_raw_CRCvCTL, AUC_adj_CRCvCTL, slope_ratio_CTL_CRC,
                              ifelse(direction_flip, "\nDIRECTION FLIPS", "")))
p_diag <- ggplot(diag_long, aes(blood, eigengene_raw, colour = grp2)) +
  annotate("rect", xmin = ovl_lo, xmax = ovl_hi, ymin = -Inf, ymax = Inf, fill = "grey85", alpha = 0.6) +
  geom_point(size = 1.1, alpha = 0.8) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.7, formula = y ~ x) +
  geom_text(data = flip_lab, aes(x = -Inf, y = Inf, label = lab), inherit.aes = FALSE,
            hjust = -0.03, vjust = 1.15, size = 2.4, lineheight = 0.9,
            fontface = ifelse(flip_lab$direction_flip, "bold", "plain")) +
  scale_colour_manual(values = c(CTL = colors$blue, `CRC (T1 + T2)` = colors$red), name = NULL) +
  facet_wrap(~ module, nrow = 1, scales = "free_y") +
  labs(x = "blood_pct", y = "Eigengene (raw data)",
       title = "Adjustment diagnostic: raw eigengene vs blood, fitted per group (grey = blood-matched zone)") +
  theme_cr(base_size = 9, title_hjust = 0) +
  theme(legend.position = "top")

report_fig <- (p_blood | p_overlap) / (p_auc | p_train) / p_group / p_diag +
  plot_layout(heights = c(1, 1, 1, 1)) +
  plot_annotation(
    title = "Sensitivity analysis: muscle WGCNA on blood-adjusted data",
    subtitle = sprintf("removeBatchEffect(covariates = blood_pct, design = ~ group) | soft power %d | %d modules",
                       soft_power, length(mod_names)),
    theme = theme(plot.title = element_text(face = "bold", size = 14))
  )
ggsave(rpt("wgcna_blood_adjusted_muscle_report.pdf"), report_fig, width = 15, height = 19, device = cairo_pdf)
ggsave(rpt("wgcna_blood_adjusted_muscle_report.png"), report_fig, width = 15, height = 19, dpi = 150, bg = "white")

saveRDS(list(config = config, soft_power = soft_power, net = net,
             module_membership = module_membership, MEs_adj = MEs_adj, MEs_orig = MEs_orig,
             me_long = me_long, blood_r = blood_r, overlap = overlap, blood_cor = blood_cor,
             module_auc = module_auc, training_direction = training_direction,
             me_lmm = me_lmm, adjustment_diag = adjustment_diag, hub_proteins = hub_proteins, ora_table = ora_table,
             module_summary = module_summary),
        dat("report_data_wgcna_blood_adjusted_muscle.rds"))

cat("\n=== Blood-adjusted muscle WGCNA: module summary ===\n")
print(module_summary, width = Inf)

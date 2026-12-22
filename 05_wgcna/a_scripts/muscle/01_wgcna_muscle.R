# ============================================================
# WGCNA Module Analysis — Muscle (blood-adjusted)
# CR Proteomics — full dataset (CTL_T1 + CRC_T1 + CRC_T2)
#
# Blood adjustment -> network construction -> module eigengenes ->
# ME mapping across groups -> ME vs contrasts (6c lmer, 6d fry,
# 6e MM-vs-GS, 6f AUC) -> blood-adjustment diagnostics (6g) ->
# ME-phenotype correlation -> ORA on module proteins
#
# BLOOD ADJUSTMENT (section 3b): blood_pct is a covariate in the muscle
# limma model, so the network is built on blood-adjusted data to match:
#   limma::removeBatchEffect(covariates = blood_pct, design = ~ cancer_time)
# The blood slope is estimated WITHIN groups (group kept in the design), so
# real group differences are not regressed away with it. Module colours are
# the adjusted network's own (assigned by module size), NOT matched to the
# unadjusted network.
#
# UNADJUSTED REFERENCE NETWORK (section 5d): built with identical settings
# on the raw data, used ONLY for the diagnostics in 6g (module overlap,
# eigengene-blood correlation before/after, and whether a module's CRC vs
# CTL direction flips with adjustment). Nothing else uses it.
#
# CAVEAT: blood_pct barely overlaps between CTL (~7-26%) and CRC (~15-70%),
# so the within-group blood slope is applied outside the range where CTL
# were observed. Training (CRC_T1 vs CRC_T2: same subjects, same biopsy
# method, similar blood) does not depend on that extrapolation.
#
# OUTPUTS: PDFs -> 05_wgcna/b_reports/muscle/<section>/
#          tables/data (xlsx, rds, TOM) -> 05_wgcna/c_data/muscle/<section>/
#   sections: 00_qc, 01_network, 02_eigengenes, 03_module_trait, 04_ora
#   c_data/muscle also holds report_data_muscle.rds (everything needed
#   for figures), module_summary_muscle.xlsx, and the blood-adjusted
#   expression matrix.
# ============================================================

# ---- 0. Setup ----
if (!require("pacman")) install.packages("pacman")
pacman::p_load(
  WGCNA, tidyverse, ggplot2, patchwork, cowplot, ggtext, ggnewscale,
  writexl, rprojroot, lmerTest, emmeans, pROC
)

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
if (!requireNamespace("clusterProfiler", quietly = TRUE)) BiocManager::install("clusterProfiler")
if (!requireNamespace("org.Hs.eg.db", quietly = TRUE)) BiocManager::install("org.Hs.eg.db")
if (!requireNamespace("limma", quietly = TRUE)) BiocManager::install("limma")  # 6d/6e fry + MM-vs-GS
library(clusterProfiler)
library(org.Hs.eg.db)

options(stringsAsFactors = FALSE)
WGCNA::enableWGCNAThreads()

root <- rprojroot::find_rstudio_root_file()
source(file.path(root, "07_figures", "a_scripts", "00_theme.R"))  # colors, theme_cr()

# ---- 1. Config ----
config <- list(
  tissue            = "muscle",
  dalist_path       = file.path(root, "02_imputation", "c_data", "muscle",
                                "muscle_imputed_dalist.RDS"),
  group_col         = "cancer_time",   # metadata col: CTL_T1 / CRC_T1 / CRC_T2
  group_levels      = c("CTL_T1", "CRC_T1", "CRC_T2"),
  subject_col       = "pid",           # subject ID, for repeated-measures blocking
  blood_col         = "blood_pct",     # covariate removed before network construction
  # TODO: character vector of metadata columns to correlate with MEs.
  # NULL = auto-detect all numeric columns in metadata (broad, unfiltered pass)
  pheno_cols        = NULL,
  # Base variable names -- your metadata already has separate pre_<name>/
  # post_<name> columns (e.g. pre_fat_kg, post_fat_kg), repeated identically
  # across a subject's CRC_T1 and CRC_T2 rows (confirmed from your actual
  # dal$metadata: CR006_T1 and CR006_T2 both show pre_fat_kg = 26.4). Delta
  # is computed directly as post_<name> - pre_<name> after deduplicating to
  # one row per subject (see section 7b) -- no cancer_time pivot needed for
  # these, unlike the module eigengene delta below, which DOES need one
  # since ME values genuinely differ per sample row. CTL subjects never
  # contribute here regardless (no PRE/POST pair to begin with).
  delta_pheno_cols  = c("fat_kg", "fat_pct", "ALM_kg", "ALM_index", "BMI",
                        "leg_ext_lbs", "chest_press_lbs", "sts_max_pwr",
                        "grip_lbs"),  # example -- edit to the variables you actually want
  power_range       = c(1:10, seq(12, 30, 2)),
  r_squared         = 0.85,
  network_type      = "signed",
  tom_type          = "signed",
  min_module_size   = 30,
  merge_cut_height  = 0.25,
  deep_split        = 2,
  # modulePreservation() permutation count (section 5c). WGCNA's own
  # recommended default is 200 for results you'd actually report, but that
  # can be slow with ~2000 proteins -- drop to ~50 for a fast first look,
  # then bump back to 200 (or higher) for the number that goes in the
  # manuscript. More permutations = more stable/precise Zsummary estimate,
  # not a different test.
  n_permutations    = 200,
  ora_pvalue_cutoff = 0.05,
  ora_qvalue_cutoff = 0.2,
  fdr_method        = "BH",
  report_dir        = file.path(root, "05_wgcna", "b_reports", "muscle"),
  data_dir          = file.path(root, "05_wgcna", "c_data",    "muscle")
)

# PDFs/PNGs go to report_dir, everything else (xlsx, rds, TOM files) to
# data_dir -- same <section>/ subfolder in both.
build_output_path <- function(...) {
  rel  <- file.path(...)
  base <- if (grepl("\\.(pdf|png)$", rel, ignore.case = TRUE)) config$report_dir else config$data_dir
  p    <- file.path(base, rel)
  dir.create(dirname(p), recursive = TRUE, showWarnings = FALSE)
  p
}

# ---- 2. Load data ----
dal <- readRDS(config$dalist_path)

# proteins x samples -> samples x proteins for WGCNA
# TODO: confirm the correct DAList accessor for your build of proteoDA
# (e.g. dal$data vs dal$e_data) — swap in whichever holds normalized abundance
expr_raw <- t(dal$data)   # unadjusted; blood-adjusted copy (expr_mat) built in 3b
if ("sample_id" %in% colnames(dal$metadata)) {
  meta <- as_tibble(dal$metadata)
} else {
  meta <- dal$metadata %>% as_tibble(rownames = "sample_id")
}

stopifnot(all(rownames(expr_raw) == meta$sample_id))

# gene symbol lookup for tables (falls back to the UniProt ID)
gene_of <- function(u) dplyr::coalesce(dal$annotation$gene[match(u, dal$annotation$uniprot_id)], u)

# ---- 3. QC: good samples/genes + outlier check ----
gsg <- goodSamplesGenes(expr_raw, verbose = 3)
if (!gsg$allOK) {
  expr_raw <- expr_raw[gsg$goodSamples, gsg$goodGenes]
  meta <- meta %>% filter(sample_id %in% rownames(expr_raw))
}

# ---- 3b. Blood adjustment ----
# Remove the blood_pct effect from every protein, estimating the slope
# within cancer_time groups (group in the design) so group differences are
# preserved. expr_mat (adjusted) is what every network/eigengene step below
# uses; expr_raw is kept for 6d (limma/fry, blood_pct as a design
# covariate instead) and the 5d/6g diagnostics.
blood_group <- factor(meta[[config$group_col]], levels = config$group_levels)
blood       <- meta[[config$blood_col]]
if (anyNA(blood)) stop(config$blood_col, " has missing values -- removeBatchEffect needs it complete.")

expr_mat <- t(limma::removeBatchEffect(t(expr_raw), covariates = blood,
                                        design = stats::model.matrix(~ blood_group)))

protein_blood_r <- tibble(
  protein  = colnames(expr_raw),
  gene     = gene_of(colnames(expr_raw)),
  r_raw    = as.numeric(stats::cor(expr_raw, blood)),
  r_adj    = as.numeric(stats::cor(expr_mat, blood)),
  # after removing group means -- what the adjustment targets (should be ~0)
  r_raw_within = as.numeric(stats::cor(resid(lm(expr_raw ~ blood_group)), blood)),
  r_adj_within = as.numeric(stats::cor(resid(lm(expr_mat ~ blood_group)), blood))
)
message(sprintf(
  "3b: protein-blood |r| (median) raw %.2f -> adjusted %.2f; within-group raw %.2f -> adjusted %.2f",
  median(abs(protein_blood_r$r_raw)), median(abs(protein_blood_r$r_adj)),
  median(abs(protein_blood_r$r_raw_within)), median(abs(protein_blood_r$r_adj_within))))
message(sprintf("3b: %s range -- %s", config$blood_col,
                paste(sprintf("%s %.1f-%.1f", levels(blood_group),
                              tapply(blood, blood_group, min), tapply(blood, blood_group, max)),
                      collapse = ", ")))

saveRDS(expr_mat, build_output_path(paste0("expr_blood_adjusted_", config$tissue, ".rds")))

sample_tree <- hclust(dist(expr_mat), method = "average")

pdf_path <- build_output_path("00_qc", paste0("sample_clustering_", config$tissue, ".pdf"))
cairo_pdf(pdf_path, width = 10, height = 6)
plot(sample_tree, main = paste("Sample clustering (blood-adjusted) —", config$tissue),
     sub = "", xlab = "", cex = 0.7)
dev.off()

# Inspect the plot; if there's a clear outlier branch, cut it manually:
# cut_h <- 40
# keep <- cutreeStatic(sample_tree, cutHeight = cut_h, minSize = 10) == 1
# expr_mat <- expr_mat[keep, ]; meta <- meta %>% filter(sample_id %in% rownames(expr_mat))

# ---- 4. Soft-thresholding power ----
sft <- pickSoftThreshold(
  expr_mat, powerVector = config$power_range,
  networkType = config$network_type, verbose = 5
)

sft_df <- sft$fitIndices %>%
  dplyr::mutate(scale_free_r2 = -sign(slope) * SFT.R.sq)

p_sft <- ggplot(sft_df, aes(Power, scale_free_r2, label = Power)) +
  geom_hline(yintercept = config$r_squared, linetype = "dashed", color = "grey50") +
  geom_text(color = colors$primary) +
  labs(x = "Soft threshold power", y = expression(Signed~R^2),
       title = paste("Scale-free topology fit (blood-adjusted) —", config$tissue)) +
  theme_cr()

p_conn <- ggplot(sft_df, aes(Power, mean.k., label = Power)) +
  geom_text(color = colors$primary) +
  labs(x = "Soft threshold power", y = "Mean connectivity",
       title = paste("Mean connectivity —", config$tissue)) +
  theme_cr()

pdf_path <- build_output_path("00_qc", paste0("soft_threshold_", config$tissue, ".pdf"))
cairo_pdf(pdf_path, width = 10, height = 5)
print(p_sft + p_conn)
dev.off()

# lowest power reaching R^2 >= 0.8; falls back to max tested power otherwise
soft_power <- sft_df$Power[which(sft_df$scale_free_r2 >= config$r_squared)][1]
if (is.na(soft_power)) soft_power <- max(config$power_range)
message("Selected soft power: ", soft_power)

# ---- 5. Network construction ----
# clusterProfiler/org.Hs.eg.db (loaded above, for the ORA step later in this
# script) pull in Bioconductor's BiocGenerics, which redefines cor() as an
# S4 generic. blockwiseModules() internally calls cor() expecting WGCNA's
# own C-implemented version -- the only one that accepts the extra
# weights.x/weights.y/cosine arguments it passes -- so once BiocGenerics'
# cor sits ahead of WGCNA's in the search path, that internal call breaks
# with "unused arguments". Re-point cor at WGCNA's version for exactly this
# call, then restore it immediately after so nothing later in the script is
# silently affected by a lingering global override.
cor <- WGCNA::cor

net <- blockwiseModules(
  expr_mat,
  power             = soft_power,
  networkType       = config$network_type,
  TOMType           = config$tom_type,
  minModuleSize     = config$min_module_size,
  mergeCutHeight    = config$merge_cut_height,
  deepSplit         = config$deep_split,
  numericLabels     = TRUE,
  saveTOMs          = TRUE,
  saveTOMFileBase   = build_output_path("01_network", paste0("TOM_", config$tissue)),
  pamRespectsDendro = FALSE,
  verbose           = 3
)

cor <- stats::cor  # restore immediately -- see note above

module_labels <- net$colors
module_colors <- labels2colors(module_labels)
names(module_colors) <- colnames(expr_mat)

MEs <- net$MEs %>% orderMEs()
# net$MEs column names are "ME0", "ME1", ... because blockwiseModules() was
# run with numericLabels = TRUE. module_colors (used for module_membership)
# converts those same integer labels via labels2colors() — MEs needs the
# identical conversion, or its column names and module_membership$module
# silently refer to two different label vocabularies for the same modules.
me_numeric_labels <- as.numeric(gsub("^ME", "", colnames(MEs)))
colnames(MEs) <- labels2colors(me_numeric_labels)

pdf_path <- build_output_path("01_network", paste0("dendrogram_modules_", config$tissue, ".pdf"))
cairo_pdf(pdf_path, width = 10, height = 6)
plotDendroAndColors(
  net$dendrograms[[1]], module_colors[net$blockGenes[[1]]],
  groupLabels = "Module", dendroLabels = FALSE,
  addGuide = TRUE, hang = 0.03
)
dev.off()

module_membership <- tibble(
  protein = colnames(expr_mat),
  gene    = gene_of(colnames(expr_mat)),
  module  = unname(module_colors)  # module_colors carries protein-ID names from
  # labels2colors() above; strip them here so
  # this column is a plain character vector
)

write_xlsx(
  list(module_membership = module_membership),
  build_output_path("01_network", paste0("module_membership_", config$tissue, ".xlsx"))
)

# ---- 5b. Intramodular connectivity (kME) and hub proteins ----
# kME = correlation of each protein's own expression with each module
# eigengene. A protein's kME with its OWN assigned module is the standard
# WGCNA measure of how "hub-like" it is -- high kME means its expression
# pattern closely tracks the module's overall trend. Hub proteins = top N
# per module ranked by kME_own_module (raw, not absolute value -- module
# assignment already aligns direction for the large majority of member
# proteins under a signed/signed-hybrid network; a NEGATIVE kME_own_module
# would mean a protein assigned to a module while trending opposite its
# eigengene, which is unusual and worth a manual look if it shows up among
# your "top" hits rather than silently ranking it as a strong hub).
# NOT using WGCNA::signedKME() here: it assumes MEs columns start with the
# literal "ME" prefix (WGCNA's standard convention, e.g. "MEred") and
# strips what it assumes are those first 2 characters before prepending
# outputColumnName. Our MEs columns were deliberately renamed to bare color
# names earlier in this pipeline (fixing the numeric-vs-color-label
# mismatch), so signedKME() instead strips the first 2 LETTERS of each
# color name (e.g. "red" -> "d", "black" -> "ack") -- silently mangled
# column names, not an error. kME is mathematically just the correlation
# of each protein's expression with each module eigengene ("signed" only
# means sign-preserving vs. an absolute-value variant elsewhere in WGCNA),
# so computing it directly sidesteps signedKME()'s naming assumption
# entirely rather than working around it.
kME <- as.data.frame(stats::cor(expr_mat, MEs, use = "pairwise.complete.obs"))
rownames(kME) <- colnames(expr_mat)
colnames(kME) <- colnames(MEs)

HUB_TOP_N <- 10  # top N proteins per module by kME with their own module

hub_proteins <- module_membership %>%
  filter(module != "grey") %>%
  rowwise() %>%
  dplyr::mutate(kME_own_module = kME[protein, module]) %>%
  ungroup() %>%
  group_by(module) %>%
  slice_max(kME_own_module, n = HUB_TOP_N, with_ties = FALSE) %>%
  ungroup() %>%
  arrange(module, desc(kME_own_module)) %>%
  dplyr::left_join(protein_blood_r %>% dplyr::select(protein, r_blood_raw = r_raw), by = "protein")

write_xlsx(
  list(hub_proteins = hub_proteins),
  build_output_path("01_network", paste0("hub_proteins_", config$tissue, ".xlsx"))
)

# ---- 5c. Module preservation: whole-dataset modules in CRC-only subset ----
# Network construction (section 5) uses the FULL dataset (CTL + CRC_T1 +
# CRC_T2) rather than a CRC-only subset, primarily because the CRC-only
# subset is only ~12-13 independent SUBJECTS (CRC_T1/CRC_T2 are repeated
# measures on the same people, not independent samples -- WGCNA's network
# estimation has no equivalent of limma's duplicateCorrelation() blocking,
# so those 25 rows behave statistically closer to 12-13 than 25), below
# WGCNA's rough floor of ~15-20 for stable module detection. The whole
# dataset (~22 independent subjects: 10 CTL + 12 CRC) is better-supported.
#
# But the whole-dataset network was built across a real structural
# confound: CTL used Bergstrom needle biopsy, CRC used microneedle --
# module topology could partly reflect that difference rather than pure
# biology. Rather than assume either way, this step tests it directly:
# do the whole-dataset modules hold up (same proteins staying correlated
# with each other) when evaluated ONLY on the CRC-only subset, where that
# confound doesn't exist?
#
# Interpretation (Langfelder & Horvath, 2011 preservation statistics):
#   Zsummary.pres > 10 : strong evidence of preservation
#   Zsummary.pres 2-10 : weak-to-moderate evidence
#   Zsummary.pres < 2  : no evidence of preservation -- this module's
#     structure may be substantially shaped by the CTL-vs-CRC split
#     (including the biopsy-method confound) rather than biology that
#     holds specifically within the CRC-only subset. Treat outcome-variable
#     correlations for a non-preserved module with real caution.
crc_sample_ids <- meta %>%
  dplyr::filter(.data[[config$group_col]] %in% c("CRC_T1", "CRC_T2")) %>%
  dplyr::pull(sample_id)

expr_mat_crc_only <- expr_mat[rownames(expr_mat) %in% crc_sample_ids, , drop = FALSE]

message(sprintf(
  "Module preservation: testing %d whole-dataset modules (excluding grey) against a CRC-only subset (n = %d samples, %d proteins). nPermutations = %d -- this can take a while.",
  length(unique(module_colors)) - 1L,
  nrow(expr_mat_crc_only), ncol(expr_mat_crc_only), config$n_permutations
))

multi_expr <- list(
  whole_dataset = list(data = as.data.frame(expr_mat)),
  crc_only      = list(data = as.data.frame(expr_mat_crc_only))
)
multi_color <- list(whole_dataset = module_colors)

# Same cor() masking issue as section 5 (BiocGenerics S4 generic from
# clusterProfiler/org.Hs.eg.db) -- modulePreservation() also calls cor()
# internally and needs WGCNA's version specifically.
cor <- WGCNA::cor

set.seed(26)
mod_preservation <- modulePreservation(
  multi_expr,
  multi_color,
  referenceNetworks = 1,
  nPermutations     = config$n_permutations,
  randomSeed        = 26,
  quickCor          = 0,
  permutedStatisticsFile = build_output_path("01_network", paste0("permutedStats_", config$tissue, ".RData")),
  verbose           = 3
)

cor <- stats::cor  # restore immediately -- see note above

preservation_Z <- mod_preservation$preservation$Z$ref.whole_dataset$inColumnsAlsoPresentIn.crc_only %>%
  tibble::as_tibble(rownames = "module") %>%
  dplyr::select(module, moduleSize, Zsummary.pres)

# medianRank.pres lives in a SEPARATE component from Zsummary.pres -- WGCNA
# splits Z-transformed statistics ($preservation$Z$...) from raw/observed
# statistics ($preservation$observed$...) into two different tables, not
# one combined data frame.
preservation_observed <- mod_preservation$preservation$observed$ref.whole_dataset$inColumnsAlsoPresentIn.crc_only %>%
  tibble::as_tibble(rownames = "module") %>%
  dplyr::select(module, medianRank.pres)

preservation_stats <- preservation_Z %>%
  dplyr::left_join(preservation_observed, by = "module") %>%
  # "gold" is WGCNA's internal random-reference module (used to calibrate
  # the null distribution), not a real co-expression module -- exclude it
  # alongside "grey" (unassigned proteins), same convention as ORA/hub
  # proteins elsewhere in this script.
  dplyr::filter(!module %in% c("gold", "grey")) %>%
  dplyr::arrange(dplyr::desc(Zsummary.pres))

message("\nModule preservation summary (Zsummary.pres > 10 = strong, 2-10 = weak/moderate, <2 = none):")
print(preservation_stats)

p_preservation <- ggplot(preservation_stats,
                         aes(x = reorder(module, Zsummary.pres), y = Zsummary.pres, fill = module)) +
  geom_col() +
  geom_hline(yintercept = c(2, 10), linetype = "dashed", color = "grey40") +
  scale_fill_identity() +
  coord_flip() +
  labs(x = NULL, y = "Zsummary.pres",
       title = paste("Module preservation in CRC-only subset —", config$tissue),
       subtitle = "Dashed lines: Zsummary.pres = 2 (weak) and 10 (strong) preservation thresholds") +
  theme_cr()

pdf_path <- build_output_path("01_network", paste0("module_preservation_", config$tissue, ".pdf"))
cairo_pdf(pdf_path, width = 8, height = max(4, nrow(preservation_stats) * 0.5))
print(p_preservation)
dev.off()

write_xlsx(
  list(preservation_stats = preservation_stats),
  build_output_path("01_network", paste0("module_preservation_", config$tissue, ".xlsx"))
)

# ---- 5d. Unadjusted reference network (diagnostics only) ----
# Same settings as section 5, on expr_raw. Used ONLY by 6g (overlap with the
# adjusted modules, eigengene-blood correlation before/after, direction
# flips). Adjusted module colours are NOT relabelled to match it.
sft_ref <- pickSoftThreshold(expr_raw, powerVector = config$power_range,
                             networkType = config$network_type, verbose = 0)
sft_ref_df <- sft_ref$fitIndices %>% dplyr::mutate(scale_free_r2 = -sign(slope) * SFT.R.sq)
soft_power_ref <- sft_ref_df$Power[which(sft_ref_df$scale_free_r2 >= config$r_squared)][1]
if (is.na(soft_power_ref)) soft_power_ref <- max(config$power_range)
message("5d: reference (unadjusted) soft power: ", soft_power_ref)

cor <- WGCNA::cor   # same BiocGenerics masking issue as section 5
net_ref <- blockwiseModules(
  expr_raw,
  power             = soft_power_ref,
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

ref_colors <- labels2colors(net_ref$colors)
names(ref_colors) <- colnames(expr_raw)

module_membership_ref <- tibble(protein = colnames(expr_raw), gene = gene_of(colnames(expr_raw)),
                                module_unadjusted = unname(ref_colors),
                                module_adjusted   = unname(module_colors[colnames(expr_raw)]))

module_overlap <- as_tibble(table(adjusted = module_membership_ref$module_adjusted,
                                  unadjusted = module_membership_ref$module_unadjusted),
                            n = "n_proteins") %>%
  dplyr::group_by(adjusted) %>%
  dplyr::mutate(pct_of_adjusted = 100 * n_proteins / sum(n_proteins)) %>%
  dplyr::ungroup()

write_xlsx(
  list(module_membership = module_membership_ref,
       overlap           = module_overlap %>% dplyr::filter(n_proteins > 0) %>%
                             dplyr::arrange(adjusted, dplyr::desc(n_proteins)),
       soft_threshold    = sft_ref_df),
  build_output_path("01_network", paste0("reference_unadjusted_network_", config$tissue, ".xlsx"))
)

# ---- 6. Module eigengenes across groups ----
me_long <- MEs %>%
  as_tibble(rownames = "sample_id") %>%
  left_join(meta, by = "sample_id") %>%
  pivot_longer(cols = all_of(colnames(MEs)), names_to = "module", values_to = "eigengene") %>%
  dplyr::mutate(!!config$group_col := factor(.data[[config$group_col]], levels = config$group_levels))

p_me_group <- ggplot(me_long, aes(x = .data[[config$group_col]], y = eigengene, fill = module)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.15, size = 0.8, alpha = 0.5) +
  scale_fill_identity() +
  facet_wrap(~ module, scales = "free_y") +
  labs(x = NULL, y = "Module eigengene",
       title = paste("Module eigengenes across groups (blood-adjusted) —", config$tissue)) +
  theme_cr() +
  theme(legend.position = "none")

pdf_path <- build_output_path("02_eigengenes", paste0("me_by_group_", config$tissue, ".pdf"))
cairo_pdf(pdf_path, width = 12, height = 8)
print(p_me_group)
dev.off()

# ---- 6b. ME ~ group, blocking on subject (repeated-measures aware) ----
# CRC_T1/CRC_T2 are paired within subject; CTL_T1 is baseline-only.
# lmer with a subject random intercept respects that pairing, unlike a
# naive one-way ANOVA on the pooled groups.
test_me_group <- function(module_name) {
  df <- me_long %>% filter(module == module_name)
  fm <- reformulate(c(config$group_col, paste0("(1|", config$subject_col, ")")),
                    response = "eigengene")
  fit <- lmerTest::lmer(fm, data = df)
  anova_tab <- anova(fit) %>% as_tibble(rownames = "term") %>% dplyr::mutate(module = module_name)
  pairwise <- emmeans::emmeans(fit, specs = config$group_col) %>%
    pairs(adjust = "none") %>% as_tibble() %>% dplyr::mutate(module = module_name)   # raw p; BH below
  list(anova = anova_tab, pairwise = pairwise)
}

# grey = unassigned proteins, not a module -- excluded from the tests and
# from the multiple-testing families below
me_group_tests <- map(setdiff(colnames(MEs), "grey"), test_me_group)
me_group_anova <- map_dfr(me_group_tests, "anova") %>%
  dplyr::mutate(p_adj = p.adjust(`Pr(>F)`, method = config$fdr_method))
me_group_pairwise <- map_dfr(me_group_tests, "pairwise")
# MULTIPLE TESTING: p.value is the RAW p for each module x contrast
# (pairs(adjust = "none")). p_adj = BH across modules WITHIN each contrast
# (one family per contrast: all modules' CRC vs CTL, all modules' CRC+RET vs
# CTL, all modules' CRC+RET vs CRC) -- the same correction as module fry (6d)
# and module AUC (6f), so eigengene and protein-level calls are comparable.
# A single correction (BH on raw p), not Tukey within module + BH on top.
# Downstream code (mc_long sig, Figure 6 brackets) reads p_adj.
me_group_pairwise <- me_group_pairwise %>%
  dplyr::group_by(contrast) %>%
  dplyr::mutate(p_adj = p.adjust(p.value, method = config$fdr_method)) %>%
  dplyr::ungroup()

write_xlsx(
  list(anova = me_group_anova, pairwise_contrasts = me_group_pairwise),
  build_output_path("02_eigengenes", paste0("me_group_stats_", config$tissue, ".xlsx"))
)

# ---- 6c. Module eigengene vs. named contrast (repeated-measures aware) ----
# "Correlating modules with contrasts" isn't a Pearson-style correlation --
# contrasts are group comparisons, not continuous per-sample traits. This
# reuses me_group_pairwise (the lmer/subject-blocked emmeans contrasts from
# 6b) rather than computing a separate point-biserial correlation, which
# would reintroduce the same independence problem already flagged for the
# phenotype heatmap in step 7.
#
# SIGN CONVENTION: emmeans::pairs() reports "earlier factor level minus
# later level" (e.g. "CTL_T1 - CRC_T1"), the OPPOSITE of this pipeline's
# limma contrasts (Baseline_CRCvCTL = CRC_T1 - CTL_T1, confirmed from
# 06_fry_reversal_signature_muscle_CRC.R's makeContrasts() call). Flipping
# sign here so a positive estimate means the same direction as a positive
# logFC in your limma output -- get this wrong and every module's direction
# in this heatmap reads backwards relative to your actual DE results.
contrast_definition <- list(
  Cancer = c(from = "CTL_T1",  to = "CRC_T1"),
  Residual = c(from = "CTL_T1",  to = "CRC_T2"),
  Training = c(from = "CRC_T1", to = "CRC_T2")
)

contrast_display_labels <- c(
  Cancer = "CRC vs CTL",
  Residual = "CRC+RET vs CTL",
  Training = "CRC+RET vs CRC"
)

# Matches one emmeans contrast string (e.g. "CTL_T1 - CRC_T1") to one of
# the 3 named limma contrasts regardless of which order emmeans printed the
# two levels in, and returns the sign flip needed to reorient it to match
# limma's "to - from" convention.
map_emmeans_contrast <- function(contrast_str) {
  parts <- trimws(strsplit(contrast_str, "-")[[1]])
  match_idx <- purrr::detect_index(contrast_definition, function(def) setequal(parts, unname(def)))
  if (match_idx == 0) return(tibble(named_contrast = NA_character_, sign_flip = NA_real_))
  def <- contrast_definition[[match_idx]]
  # emmeans prints "from - to" when its first term equals our `from` --
  # negate to reorient as "to - from", matching limma's convention.
  sign_flip <- if (parts[1] == unname(def["from"])) -1 else 1
  tibble(named_contrast = names(contrast_definition)[match_idx], sign_flip = sign_flip)
}

me_contrast <- me_group_pairwise %>%
  rowwise() %>%
  dplyr::mutate(map_emmeans_contrast(contrast)) %>%
  ungroup() %>%
  filter(!is.na(named_contrast)) %>%
  dplyr::mutate(
    estimate_oriented = estimate * sign_flip,
    t_oriented        = t.ratio * sign_flip,
    # r-equivalent effect size from the subject-blocked model:
    # r = t / sqrt(t^2 + df). Correlation-scale (bounded -1..1) like a
    # classic WGCNA module-trait cell, but still respects CRC_T1/T2
    # pairing -- unlike a naive point-biserial r on a 0/1 group code.
    # Approximate, since df comes from the mixed model (Satterthwaite/KR).
    r_equiv           = t_oriented / sqrt(t_oriented^2 + df),
    named_contrast    = factor(named_contrast, levels = names(contrast_definition))
  )

n_expected <- length(unique(me_group_pairwise$module)) * length(contrast_definition)
message(sprintf(
  "Module x contrast: mapped %d of %d pairwise rows to the 3 named contrasts (expected %d = %d modules x %d contrasts)",
  nrow(me_contrast), nrow(me_group_pairwise), n_expected,
  length(unique(me_group_pairwise$module)), length(contrast_definition)
))
if (nrow(me_contrast) != n_expected) {
  warning("Not every module x contrast combination mapped cleanly -- check emmeans contrast string format against contrast_definition above before trusting this heatmap.")
}

mc_long <- me_contrast %>%
  dplyr::mutate(
    label = sprintf("%.2f\n(%.3f)", estimate_oriented, p_adj),   # estimate (FDR)
    sig   = p_adj < 0.05
  )

p_mc <- ggplot(mc_long, aes(x = named_contrast, y = module, fill = estimate_oriented)) +
  geom_tile(color = "white") +
  geom_tile(data = filter(mc_long, sig), fill = NA, color = "black", linewidth = 1) +
  geom_text(aes(label = label), size = 2.5) +
  scale_fill_gradient2(low = colors$blue, mid = "white", high = colors$red, midpoint = 0) +
  scale_x_discrete(labels = contrast_display_labels[levels(mc_long$named_contrast)]) +
  labs(x = NULL, y = NULL, fill = "\u0394 ME",
       title = paste("Module eigengene vs. contrast \u2014", config$tissue),
       subtitle = "lmer estimate (FDR); subject-blocked; BH across modules within contrast; black outline = FDR < 0.05") +
  theme_cr() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

pdf_path <- build_output_path("02_eigengenes", paste0("me_contrast_heatmap_", config$tissue, ".pdf"))
cairo_pdf(pdf_path, width = 8, height = max(6, ncol(MEs) * 0.4))
print(p_mc)
dev.off()

# Same heatmap on the r-equivalent scale -- reads like a classic WGCNA
# module-trait heatmap (fixed -1..1 limits), so cells are comparable
# across modules regardless of each eigengene's raw spread.
p_mc_r <- ggplot(mc_long, aes(x = named_contrast, y = module, fill = r_equiv)) +
  geom_tile(color = "white") +
  geom_tile(data = filter(mc_long, sig), fill = NA, color = "black", linewidth = 1) +
  geom_text(aes(label = sprintf("%.2f\n(%.3f)", r_equiv, p_adj)), size = 2.5) +
  scale_fill_gradient2(low = colors$blue, mid = "white", high = colors$red,
                       midpoint = 0, limits = c(-1, 1)) +
  scale_x_discrete(labels = contrast_display_labels[levels(mc_long$named_contrast)]) +
  labs(x = NULL, y = NULL, fill = "r (equiv.)",
       title = paste("Module eigengene vs. contrast —", config$tissue),
       subtitle = "r from lmer t (FDR); subject-blocked; BH across modules within contrast; black outline = FDR < 0.05") +
  theme_cr() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

pdf_path <- build_output_path("02_eigengenes", paste0("me_contrast_heatmap_r_", config$tissue, ".pdf"))
cairo_pdf(pdf_path, width = 8, height = max(6, ncol(MEs) * 0.4))
print(p_mc_r)
dev.off()

write_xlsx(
  list(module_contrast = mc_long %>% dplyr::select(-sign_flip)),
  build_output_path("02_eigengenes", paste0("me_contrast_", config$tissue, ".xlsx"))
)

# ---- 6d. Module protein-set tests on the named contrasts (limma fry) ----
# Complements 6c at the PROTEIN level: 6c asks whether the module's single
# summary number (the eigengene) shifts in each contrast; fry asks whether
# the module's member proteins, using every protein's own limma statistic,
# shift together in that contrast. Agreement in direction + significance
# between the two is the robustness check worth reporting.
#
# DESIGN: fit here on the UNADJUSTED data (expr_raw) as
#   ~ 0 + cancer_time + blood_pct, blocking on pid via duplicateCorrelation()
# -- blood is handled as a design covariate (as in the muscle limma DA
# blood_pct model) rather than by pre-adjusting the data, which would
# understate residual df. Same samples and protein set as the network.
#
# SIGN: contrasts are built as "to - from" from contrast_definition, the
# same orientation as estimate_oriented in 6c, so fry's Up/Down and 6c's
# sign are directly comparable (checked explicitly below).
#
# fry's own FDR is BH across modules WITHIN each contrast (sets tested
# together in one call), matching the project's BH default.
stopifnot(all(rownames(expr_mat) == meta$sample_id))

limma_expr  <- t(expr_raw)  # proteins x samples, UNADJUSTED; blood_pct is in the design below
limma_group <- factor(meta[[config$group_col]], levels = config$group_levels)
limma_block <- meta[[config$subject_col]]
limma_covar <- meta[[config$blood_col]]

limma_design <- stats::model.matrix(~ 0 + limma_group + limma_covar)
colnames(limma_design) <- c(levels(limma_group), config$blood_col)

contrast_strings <- vapply(contrast_definition,
                           function(d) paste0(d[["to"]], " - ", d[["from"]]),
                           character(1))
contrast_matrix <- limma::makeContrasts(contrasts = contrast_strings, levels = limma_design)
colnames(contrast_matrix) <- names(contrast_definition)

limma_corfit <- limma::duplicateCorrelation(limma_expr, limma_design, block = limma_block)
limma_rho    <- limma_corfit$consensus.correlation
message(sprintf("6d: duplicateCorrelation consensus within-subject correlation = %.3f", limma_rho))

limma_fit <- limma::lmFit(limma_expr, limma_design, block = limma_block, correlation = limma_rho) %>%
  limma::contrasts.fit(contrast_matrix) %>%
  limma::eBayes()

module_sets <- split(module_membership$protein, module_membership$module)
module_sets <- module_sets[names(module_sets) != "grey"]
module_idx  <- limma::ids2indices(module_sets, rownames(limma_expr))

module_fry <- purrr::map_dfr(names(contrast_definition), function(cn) {
  res <- limma::fry(
    limma_expr, index = module_idx, design = limma_design,
    contrast = contrast_matrix[, cn],
    block = limma_block, correlation = limma_rho,
    sort = "none"
  )
  if (!"FDR" %in% colnames(res)) res$FDR <- res$PValue  # fry omits FDR when only 1 set
  tibble::as_tibble(res, rownames = "module") %>%
    dplyr::transmute(
      module,
      named_contrast = cn,
      n_proteins     = NGenes,
      direction      = Direction,
      p              = PValue,
      fdr            = FDR,
      p_mixed        = PValue.Mixed,
      fdr_mixed      = FDR.Mixed
    )
}) %>%
  # attach 6c's eigengene estimate for the same module x contrast
  dplyr::left_join(
    me_contrast %>%
      dplyr::transmute(module, named_contrast = as.character(named_contrast),
                       me_estimate_oriented = estimate_oriented, me_p = p.value),
    by = c("module", "named_contrast")
  ) %>%
  dplyr::mutate(
    direction_agrees_with_me = sign(me_estimate_oriented) == dplyr::if_else(direction == "Up", 1, -1),
    signed_neg_log_fdr       = dplyr::if_else(direction == "Up", 1, -1) * -log10(fdr),
    sig                      = fdr < 0.05,
    named_contrast           = factor(named_contrast, levels = names(contrast_definition))
  )

message(sprintf(
  "6d: fry direction agrees with eigengene direction (6c) in %d of %d module x contrast cells; %d cells FDR < 0.05.",
  sum(module_fry$direction_agrees_with_me, na.rm = TRUE), nrow(module_fry), sum(module_fry$sig)
))

p_fry <- ggplot(module_fry, aes(x = named_contrast, y = module, fill = signed_neg_log_fdr)) +
  geom_tile(color = "white") +
  geom_tile(data = dplyr::filter(module_fry, sig), fill = NA, color = "black", linewidth = 1) +
  geom_text(aes(label = sprintf("%s\n(%.3f)", direction, fdr)), size = 2.5) +
  scale_fill_gradient2(low = colors$blue, mid = "white", high = colors$red, midpoint = 0) +
  scale_x_discrete(labels = contrast_display_labels[levels(module_fry$named_contrast)]) +
  labs(x = NULL, y = NULL, fill = "signed\n-log10 FDR",
       title = paste("Module member response (fry) —", config$tissue),
       subtitle = "Direction (FDR); subject-blocked limma; black outline = FDR < 0.05") +
  theme_cr() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

pdf_path <- build_output_path("02_eigengenes", paste0("module_fry_heatmap_", config$tissue, ".pdf"))
cairo_pdf(pdf_path, width = 8, height = max(6, length(module_sets) * 0.4))
print(p_fry)
dev.off()

# Protein-level DE from the same fit -- needed for 6e, exported for
# reference (~ 0 + cancer_time + blood_pct, subject-blocked).
limma_de <- purrr::map_dfr(names(contrast_definition), function(cn) {
  limma::topTable(limma_fit, coef = cn, number = Inf, sort.by = "none") %>%
    tibble::as_tibble(rownames = "protein") %>%
    dplyr::mutate(named_contrast = cn)
})

write_xlsx(
  c(list(module_fry = module_fry),
    split(limma_de, limma_de$named_contrast)),
  build_output_path("02_eigengenes", paste0("module_fry_", config$tissue, ".xlsx"))
)

# ---- 6e. Module membership (kME) vs. protein significance (GS) ----
# Classic WGCNA "MM vs GS": within each module, correlate each member
# protein's kME with its OWN module against its moderated t for a contrast
# (signed GS -- t rather than logFC so per-protein variance is accounted
# for). A strong positive r means the proteins most central to the module
# are also the ones most changed in that contrast -> the module behaves as
# a coherent unit, not a few DE proteins that happened to land in it.
#
# CAVEAT: cor.test() treats member proteins as independent, which they are
# not (they were grouped BECAUSE they co-vary), so these p-values are
# anti-conservative. Treat r as descriptive; 6d (fry) is the inferential
# test of module-level response.
kME_mat <- as.matrix(kME)

mm_gs_points <- module_membership %>%
  dplyr::filter(module != "grey") %>%
  dplyr::mutate(kME_own_module = kME_mat[cbind(match(protein, rownames(kME_mat)),
                                               match(module, colnames(kME_mat)))]) %>%
  dplyr::inner_join(limma_de %>% dplyr::select(protein, named_contrast, logFC, gs_t = t),
                    by = "protein", relationship = "many-to-many") %>%
  dplyr::mutate(named_contrast = factor(named_contrast, levels = names(contrast_definition)))

mm_gs <- mm_gs_points %>%
  dplyr::group_by(module, named_contrast) %>%
  dplyr::summarise(
    n = dplyr::n(),
    r = if (n >= 5) stats::cor(kME_own_module, gs_t) else NA_real_,
    p = if (n >= 5) stats::cor.test(kME_own_module, gs_t)$p.value else NA_real_,
    .groups = "drop"
  ) %>%
  dplyr::mutate(fdr = p.adjust(p, method = config$fdr_method))

for (cn in names(contrast_definition)) {
  pts  <- dplyr::filter(mm_gs_points, named_contrast == cn)
  labs_df <- dplyr::filter(mm_gs, named_contrast == cn) %>%
    dplyr::mutate(label = sprintf("r = %.2f\np = %.3g", r, p))
  
  p_mmgs <- ggplot(pts, aes(kME_own_module, gs_t)) +
    geom_hline(yintercept = 0, color = "grey70", linewidth = 0.3) +
    geom_point(aes(color = module), size = 0.9, alpha = 0.7) +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, color = "grey20", linewidth = 0.5) +
    geom_text(data = labs_df, aes(x = -Inf, y = Inf, label = label),
              hjust = -0.1, vjust = 1.2, size = 2.8, inherit.aes = FALSE) +
    scale_color_identity() +
    facet_wrap(~ module, scales = "free") +
    labs(x = "kME (own module)", y = "moderated t (GS)",
         title = paste0("Module membership vs. protein significance — ",
                        contrast_display_labels[[cn]], " — ", config$tissue),
         subtitle = "Per-module Pearson r across member proteins; descriptive (proteins are not independent)") +
    theme_cr()
  
  pdf_path <- build_output_path("02_eigengenes", "mm_vs_gs",
                                paste0("mm_vs_gs_", cn, "_", config$tissue, ".pdf"))
  cairo_pdf(pdf_path, width = 12, height = 9)
  print(p_mmgs)
  dev.off()
}

write_xlsx(
  list(mm_gs_summary = mm_gs, mm_gs_points = mm_gs_points),
  build_output_path("02_eigengenes", paste0("mm_vs_gs_", config$tissue, ".xlsx"))
)

# ---- 6f. Module discrimination (AUC) + per-subject training direction ----
# AUC asks a different question from 6c/6d: not "do the group MEANS
# differ" but "how well does this module's eigengene SEPARATE the two
# groups sample-by-sample". AUC = P(random case sample has a higher ME
# than a random control sample) -- 0.5 = complete overlap, 1/0 = perfect
# separation (higher/lower in the case group). It is the Mann-Whitney U
# rescaled, so its p-value is the Wilcoxon rank-sum test.
#
# Only for contrasts with ONE sample per subject on each side:
#   Cancer   = CRC_T1 vs CTL_T1
#   Residual = CRC_T2 vs CTL_T1
# direction = "<" orients AUC so > 0.5 = higher in the case (CRC) group,
# the same sign as estimate_oriented in 6c. 95% CI = DeLong.
#
# Training (CRC_T2 vs CRC_T1) is NOT given an AUC: the two sides are the
# same subjects, so an unpaired AUC would ignore the pairing and let
# between-subject spread swamp the within-subject change. Its analogue is
# per subject: delta ME = CRC_T2 - CRC_T1, summarised as the fraction of
# subjects whose ME rose, tested with a Wilcoxon signed-rank test.
#
# CAVEATS: (1) n is small (~10 vs ~12), so AUC CIs are wide -- report
# them, not just the point estimate. (2) In-sample: the eigengenes were
# fit on these same samples, so treat AUC as descriptive, not validated
# biomarker performance. (3) Muscle only: Cancer/Residual are confounded
# with biopsy method (Bergstrom vs microneedle).
auc_contrasts <- list(
  Cancer   = c(ctrl = "CTL_T1", case = "CRC_T1"),
  Residual = c(ctrl = "CTL_T1", case = "CRC_T2")
)

# size-descending module order (same ordering as the fig_05 scripts)
auc_module_order <- module_membership %>%
  dplyr::filter(module != "grey") %>%
  dplyr::count(module) %>%
  dplyr::arrange(dplyr::desc(n)) %>%
  dplyr::pull(module)

module_auc <- purrr::map_dfr(names(auc_contrasts), function(cn) {
  lv <- auc_contrasts[[cn]]
  purrr::map_dfr(auc_module_order, function(mod) {
    df <- me_long %>%
      dplyr::filter(module == mod, .data[[config$group_col]] %in% unname(lv)) %>%
      dplyr::mutate(case = as.character(.data[[config$group_col]]) == lv[["case"]])
    r <- pROC::roc(df$case, df$eigengene, levels = c(FALSE, TRUE),
                   direction = "<", ci = TRUE, quiet = TRUE)
    tibble::tibble(
      module         = mod,
      named_contrast = cn,
      n_ctrl         = sum(!df$case),
      n_case         = sum(df$case),
      auc            = as.numeric(r$auc),
      ci_lo          = r$ci[1],
      ci_hi          = r$ci[3],
      p              = stats::wilcox.test(eigengene ~ case, data = df)$p.value,
      roc_curve      = list(tibble::tibble(fpr = 1 - r$specificities, tpr = r$sensitivities))
    )
  })
}) %>%
  dplyr::group_by(named_contrast) %>%
  dplyr::mutate(fdr = p.adjust(p, method = config$fdr_method)) %>%  # BH across modules, within contrast
  dplyr::ungroup() %>%
  dplyr::mutate(sig = fdr < 0.05)

# Training: per-subject change in each module eigengene
training_delta <- me_long %>%
  dplyr::filter(module %in% auc_module_order,
                .data[[config$group_col]] %in% c("CRC_T1", "CRC_T2")) %>%
  dplyr::transmute(subject = .data[[config$subject_col]], module,
                   time = as.character(.data[[config$group_col]]), eigengene) %>%
  dplyr::distinct(subject, module, time, .keep_all = TRUE) %>%
  tidyr::pivot_wider(names_from = time, values_from = eigengene) %>%
  dplyr::filter(!is.na(CRC_T1), !is.na(CRC_T2)) %>%
  dplyr::mutate(delta = CRC_T2 - CRC_T1)

module_training_direction <- training_delta %>%
  dplyr::group_by(module) %>%
  dplyr::summarise(
    n_subjects   = dplyr::n(),
    n_up         = sum(delta > 0),
    prop_up      = n_up / n_subjects,
    median_delta = stats::median(delta),
    p            = stats::wilcox.test(delta, mu = 0)$p.value,
    .groups      = "drop"
  ) %>%
  dplyr::mutate(fdr = p.adjust(p, method = config$fdr_method),
                sig = fdr < 0.05,
                named_contrast = "Training")

message(sprintf(
  "6f: AUC FDR < 0.05 in %d of %d module x contrast cells (Cancer/Residual); training direction FDR < 0.05 in %d of %d modules.",
  sum(module_auc$sig), nrow(module_auc),
  sum(module_training_direction$sig), nrow(module_training_direction)
))

# ---- 6f figure: AUC forest (Cancer, Residual) | per-subject delta ME (Training) ----
auc_plot_data <- module_auc %>%
  dplyr::mutate(
    module         = factor(module, levels = rev(auc_module_order)),
    named_contrast = factor(named_contrast, levels = names(auc_contrasts)),
    point_fill     = dplyr::if_else(sig, module, "white"),
    label          = sprintf("%.2f", auc)
  )

p_auc <- ggplot(auc_plot_data, aes(x = auc, y = module)) +
  geom_vline(xintercept = 0.5, linetype = "dashed", color = colors$gray) +
  geom_linerange(aes(xmin = ci_lo, xmax = ci_hi), color = colors$gray_dark, linewidth = 0.5) +
  geom_point(aes(fill = point_fill), shape = 21, size = 3, color = colors$gray_dark, stroke = 0.6) +
  geom_text(aes(label = label), vjust = -1, size = 2.6) +
  scale_fill_identity() +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25), oob = scales::squish) +
  facet_wrap(~ named_contrast, nrow = 1,
             labeller = as_labeller(contrast_display_labels[names(auc_contrasts)])) +
  labs(x = "AUC (95% DeLong CI)", y = NULL) +
  theme_cr(base_size = 10)

train_plot_data <- training_delta %>%
  dplyr::mutate(module = factor(module, levels = rev(auc_module_order)))

train_labels <- module_training_direction %>%
  dplyr::mutate(
    module = factor(module, levels = rev(auc_module_order)),
    label  = sprintf("%d/%d up, q=%.3f", n_up, n_subjects, fdr)
  )

p_train <- ggplot(train_plot_data, aes(x = delta, y = module)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = colors$gray) +
  geom_jitter(aes(color = as.character(module)), height = 0.15, width = 0,
              size = 1.3, alpha = 0.7) +
  geom_point(data = train_labels, aes(x = median_delta, y = module, fill = as.character(module)),
             shape = 23, size = 3.2, color = colors$black, inherit.aes = FALSE) +
  geom_text(data = train_labels,
            aes(x = Inf, y = module, label = label,
                fontface = dplyr::if_else(sig, "bold", "plain")),
            hjust = 1, vjust = -0.9, size = 2.5, inherit.aes = FALSE) +
  scale_color_identity() +
  scale_fill_identity() +
  facet_wrap(~ "Training: CRC+RET vs CRC (per subject)") +
  labs(x = "Δ ME (CRC+RET − CRC)", y = NULL) +
  theme_cr(base_size = 10) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())

p_auc_fig <- (p_auc | p_train) +
  plot_layout(widths = c(2, 1.2)) +
  plot_annotation(
    title    = paste("Module discrimination —", config$tissue),
    subtitle = paste("Left: AUC of module eigengene (filled = Wilcoxon BH q < 0.05; >0.5 = higher in CRC).",
                     "Right: per-subject Δ ME, diamond = median; signed-rank BH q."),
    theme    = theme(plot.title = element_text(face = "bold"),
                     plot.subtitle = element_text(size = 8))
  )

pdf_path <- build_output_path("02_eigengenes", paste0("module_auc_", config$tissue, ".pdf"))
cairo_pdf(pdf_path, width = 11, height = max(4, length(auc_module_order) * 0.45 + 1.5))
print(p_auc_fig)
dev.off()

# ROC curves, one panel per contrast, one line per module (supplementary)
roc_plot_data <- module_auc %>%
  dplyr::select(module, named_contrast, auc, roc_curve) %>%
  tidyr::unnest(roc_curve) %>%
  dplyr::arrange(module, named_contrast, fpr, tpr) %>%
  dplyr::mutate(named_contrast = factor(named_contrast, levels = names(auc_contrasts)))

p_roc <- ggplot(roc_plot_data, aes(fpr, tpr, color = module, group = module)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = colors$gray) +
  geom_path(linewidth = 0.7) +
  scale_color_identity(guide = "legend", labels = auc_module_order, breaks = auc_module_order) +
  coord_equal() +
  facet_wrap(~ named_contrast, nrow = 1,
             labeller = as_labeller(contrast_display_labels[names(auc_contrasts)])) +
  labs(x = "1 − specificity", y = "Sensitivity", color = "Module",
       title = paste("Module eigengene ROC curves —", config$tissue)) +
  theme_cr(base_size = 10)

pdf_path <- build_output_path("02_eigengenes", paste0("module_roc_", config$tissue, ".pdf"))
cairo_pdf(pdf_path, width = 10, height = 5.5)
print(p_roc)
dev.off()

write_xlsx(
  list(module_auc                = module_auc %>% dplyr::select(-roc_curve),
       training_direction        = module_training_direction,
       training_delta_per_subject = training_delta),
  build_output_path("02_eigengenes", paste0("module_auc_", config$tissue, ".xlsx"))
)

# ---- 6g. Blood-adjustment diagnostics ----
# (a) eigengene vs blood_pct: unadjusted reference modules on raw data vs
#     adjusted modules on adjusted data. r_blood (all samples) also carries
#     any true group difference, since blood differs by group;
#     r_blood_within removes group means first and should be ~0 after
#     adjustment.
# (b) per adjusted module, the SAME proteins' eigengene on RAW data:
#     CRC vs CTL AUC raw vs adjusted (direction_flip = both clearly away
#     from 0.5 and on opposite sides -- the adjustment reversed it), blood
#     slope fitted separately within CTL and within CRC (one pooled slope is
#     used; a ratio far from 1 means it fits one group poorly), and the raw
#     CRC - CTL difference among blood-matched samples (overlap of the two
#     groups' blood ranges).
me_from <- function(x, colors) {
  me <- moduleEigengenes(x, colors = colors, excludeGrey = TRUE)$eigengenes
  colnames(me) <- sub("^ME", "", colnames(me))
  rownames(me) <- rownames(x)
  me
}
diag_modules <- auc_module_order                                   # adjusted modules, no grey
MEs_ref      <- me_from(expr_raw, ref_colors)                        # reference modules, raw data
MEs_adj_raw  <- me_from(expr_raw, module_colors[colnames(expr_raw)])[, diag_modules, drop = FALSE]
MEs_adj      <- as.data.frame(MEs)[, diag_modules, drop = FALSE]

blood_within <- function(me) as.numeric(stats::cor(resid(lm(as.matrix(me) ~ blood_group)), blood))
me_blood_cor <- dplyr::bind_rows(
  tibble(module = colnames(MEs_ref), version = "Unadjusted (reference network, raw data)",
         r_blood = as.numeric(stats::cor(MEs_ref, blood)), r_blood_within = blood_within(MEs_ref)),
  tibble(module = colnames(MEs_adj), version = "Blood-adjusted",
         r_blood = as.numeric(stats::cor(MEs_adj, blood)), r_blood_within = blood_within(MEs_adj))
)

auc_simple <- function(score, case) {
  r <- rank(score); n1 <- sum(case); n0 <- sum(!case)
  (sum(r[case]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
in_c      <- blood_group %in% c("CTL_T1", "CRC_T1")
is_crc_t1 <- blood_group[in_c] == "CRC_T1"
ovl_lo <- max(min(blood[blood_group == "CTL_T1"]), min(blood[blood_group == "CRC_T1"]))
ovl_hi <- min(max(blood[blood_group == "CTL_T1"]), max(blood[blood_group == "CRC_T1"]))
in_ovl <- in_c & blood >= ovl_lo & blood <= ovl_hi
message(sprintf("6g: blood-matched zone %.1f-%.1f%%: %d CTL, %d CRC_T1 samples",
                ovl_lo, ovl_hi, sum(in_ovl & blood_group == "CTL_T1"), sum(in_ovl & blood_group == "CRC_T1")))

slope_in <- function(y, keep) {
  f  <- if (dplyr::n_distinct(blood_group[keep]) > 1) lm(y[keep] ~ blood_group[keep] + blood[keep]) else lm(y[keep] ~ blood[keep])
  cf <- summary(f)$coefficients; i <- nrow(cf)
  c(slope = unname(cf[i, 1]), p = unname(cf[i, 4]))
}

adjustment_diag <- purrr::map_dfr(diag_modules, function(mod) {
  e_raw <- MEs_adj_raw[, mod]; e_adj <- MEs_adj[, mod]
  s_ctl <- slope_in(e_raw, blood_group == "CTL_T1")
  s_crc <- slope_in(e_raw, blood_group %in% c("CRC_T1", "CRC_T2"))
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
    matched_n_CTL = sum(in_ovl & blood_group == "CTL_T1"),
    matched_n_CRC = sum(in_ovl & blood_group == "CRC_T1"),
    matched_raw_diff_CRCminusCTL = mean(e_raw[in_ovl & blood_group == "CRC_T1"]) -
                                   mean(e_raw[in_ovl & blood_group == "CTL_T1"])
  )
})
message(sprintf("6g: %d of %d adjusted modules flip CRC vs CTL direction with adjustment.",
                sum(adjustment_diag$direction_flip), nrow(adjustment_diag)))

write_xlsx(
  list(protein_blood_r = protein_blood_r,
       eigengene_blood = me_blood_cor,
       adjustment_diag = adjustment_diag,
       module_overlap  = module_overlap %>% dplyr::filter(n_proteins > 0) %>%
                           dplyr::arrange(adjusted, dplyr::desc(n_proteins))),
  build_output_path("00_qc", paste0("blood_adjustment_", config$tissue, ".xlsx"))
)

# Diagnostic report: one page per view
p_prot_blood <- protein_blood_r %>%
  tidyr::pivot_longer(c(r_raw_within, r_adj_within), names_to = "version", values_to = "r") %>%
  dplyr::mutate(version = dplyr::recode(version, r_raw_within = "Raw", r_adj_within = "Blood-adjusted")) %>%
  ggplot(aes(r, fill = version)) +
  geom_histogram(binwidth = 0.05, boundary = 0, position = "identity", alpha = 0.6) +
  scale_fill_manual(values = c(Raw = colors$gray, `Blood-adjusted` = colors$red), name = NULL) +
  labs(x = paste("Within-group correlation of protein with", config$blood_col), y = "Proteins",
       title = paste("Protein-blood correlation before / after adjustment —", config$tissue)) +
  theme_cr(base_size = 11, title_hjust = 0)

p_me_blood <- me_blood_cor %>%
  dplyr::filter(module != "grey") %>%
  tidyr::pivot_longer(c(r_blood, r_blood_within), names_to = "type", values_to = "r") %>%
  dplyr::mutate(type = dplyr::recode(type, r_blood = "All samples", r_blood_within = "Within group"),
                version = factor(version, levels = unique(me_blood_cor$version))) %>%
  ggplot(aes(x = r, y = reorder(module, abs(r)), fill = module)) +
  geom_col(colour = "grey20", linewidth = 0.25) +
  geom_vline(xintercept = 0, linewidth = 0.4) +
  scale_fill_identity() +
  scale_x_continuous(limits = c(-1, 1)) +
  facet_grid(type ~ version, scales = "free_y") +
  labs(x = paste("Correlation of module eigengene with", config$blood_col), y = NULL,
       title = "Blood signal in module eigengenes") +
  theme_cr(base_size = 10, title_hjust = 0)

ref_order <- names(sort(table(ref_colors[ref_colors != "grey"]), decreasing = TRUE))
p_overlap <- module_overlap %>%
  dplyr::filter(adjusted != "grey") %>%
  dplyr::mutate(adjusted   = factor(adjusted, levels = rev(diag_modules)),
                unadjusted = factor(unadjusted, levels = c(ref_order, "grey"))) %>%
  ggplot(aes(unadjusted, adjusted, fill = pct_of_adjusted)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = ifelse(n_proteins > 0, n_proteins, "")), size = 3) +
  scale_fill_gradient(low = "white", high = colors$blue_dark, limits = c(0, 100),
                      name = "% of\nadjusted\nmodule") +
  labs(x = "Unadjusted reference module", y = "Blood-adjusted module",
       title = "Module overlap (protein counts)") +
  theme_cr(base_size = 10, title_hjust = 0) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "right")

diag_long <- MEs_adj_raw %>%
  tibble::as_tibble(rownames = "sample_id") %>%
  dplyr::mutate(group = blood_group, blood = blood) %>%
  tidyr::pivot_longer(dplyr::all_of(diag_modules), names_to = "module", values_to = "eigengene_raw") %>%
  dplyr::mutate(module = factor(module, levels = diag_modules),
                grp2   = dplyr::if_else(group == "CTL_T1", "CTL", "CRC (T1 + T2)"))
diag_lab <- adjustment_diag %>%
  dplyr::mutate(module = factor(module, levels = diag_modules),
                lab = sprintf("AUC raw %.2f -> adj %.2f\nslope CTL/CRC %.2f%s",
                              AUC_raw_CRCvCTL, AUC_adj_CRCvCTL, slope_ratio_CTL_CRC,
                              ifelse(direction_flip, "\nDIRECTION FLIPS", "")))
p_diag <- ggplot(diag_long, aes(blood, eigengene_raw, colour = grp2)) +
  annotate("rect", xmin = ovl_lo, xmax = ovl_hi, ymin = -Inf, ymax = Inf, fill = "grey85", alpha = 0.6) +
  geom_point(size = 1.1, alpha = 0.8) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.7, formula = y ~ x) +
  geom_text(data = diag_lab, aes(x = -Inf, y = Inf, label = lab), inherit.aes = FALSE,
            hjust = -0.03, vjust = 1.15, size = 2.4, lineheight = 0.9,
            fontface = ifelse(diag_lab$direction_flip, "bold", "plain")) +
  scale_colour_manual(values = c(CTL = colors$blue, `CRC (T1 + T2)` = colors$red), name = NULL) +
  facet_wrap(~ module, scales = "free_y") +
  labs(x = config$blood_col, y = "Eigengene (raw data)",
       title = "Adjustment diagnostic: raw eigengene of each adjusted module vs blood, fitted per group",
       subtitle = "Grey band = blood-matched zone (overlap of CTL and CRC_T1 blood ranges)") +
  theme_cr(base_size = 9, title_hjust = 0) +
  theme(legend.position = "top")

pdf_path <- build_output_path("00_qc", paste0("blood_adjustment_", config$tissue, ".pdf"))
cairo_pdf(pdf_path, width = 12, height = 9, onefile = TRUE)
print(p_prot_blood); print(p_me_blood); print(p_overlap); print(p_diag)
dev.off()

# ---- 7. Module eigengene – phenotype correlation ----
if (is.null(config$pheno_cols)) {
  pheno_cols <- meta %>% dplyr::select(where(is.numeric)) %>% colnames()
} else {
  pheno_cols <- config$pheno_cols
}

pheno_mat <- meta %>%
  filter(sample_id %in% rownames(MEs)) %>%
  arrange(match(sample_id, rownames(MEs))) %>%
  dplyr::select(all_of(pheno_cols)) %>%
  as.data.frame()
rownames(pheno_mat) <- rownames(MEs)

# NOTE: WGCNA::cor / corPvalueStudent treat samples as independent. With
# paired CRC_T1/CRC_T2 in the sample set, p-values here are anti-conservative
# for that subset — treat as descriptive/screening, not confirmatory. For a
# confirmatory version, refit trait~ME per module with the same lmer/subject
# blocking pattern used in 6b.
module_trait_cor  <- WGCNA::cor(MEs, pheno_mat, use = "pairwise.complete.obs")

# nSamples must be computed PER TRAIT COLUMN, not once for the whole matrix.
# Phenotype columns with missingness (e.g. years-since-chemo, which is
# structurally NA for CTL) get their correlation computed on a smaller
# pairwise-complete subset via `use = "pairwise.complete.obs"` above, but a
# single nrow(MEs) passed to corPvalueStudent() would apply the FULL sample
# size to every column's p-value regardless -- understating p for any
# column with missingness (same r looks "more significant" at a larger n
# than it actually was computed on).
n_per_trait <- sapply(pheno_mat, function(x) sum(!is.na(x)))
module_trait_pval <- module_trait_cor  # same dimensions, overwritten column-by-column below
for (tr in colnames(module_trait_cor)) {
  module_trait_pval[, tr] <- WGCNA::corPvalueStudent(module_trait_cor[, tr], nSamples = n_per_trait[tr])
}
module_trait_fdr  <- matrix(
  p.adjust(module_trait_pval, method = config$fdr_method),
  nrow = nrow(module_trait_pval), dimnames = dimnames(module_trait_pval)
)

mt_long <- as_tibble(module_trait_cor, rownames = "module") %>%
  pivot_longer(-module, names_to = "trait", values_to = "r") %>%
  left_join(
    as_tibble(module_trait_pval, rownames = "module") %>%
      pivot_longer(-module, names_to = "trait", values_to = "p"),
    by = c("module", "trait")
  ) %>%
  dplyr::mutate(label = sprintf("%.2f\n(%.3f)", r, p))

p_mt <- ggplot(mt_long, aes(trait, module, fill = r)) +
  geom_tile(color = "white") +
  geom_tile(data = filter(mt_long, p < 0.05), fill = NA,
            color = "black", linewidth = 1) +
  geom_text(aes(label = label), size = 2.5) +
  scale_fill_gradient2(low = colors$blue, mid = "white", high = colors$red,
                       midpoint = 0, limits = c(-1, 1)) +
  labs(x = NULL, y = NULL, fill = "r",
       title = paste("Module–trait correlations —", config$tissue),
       subtitle = "r (p); pairwise.complete — see caveat on repeated measures in script") +
  theme_cr() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

pdf_path <- build_output_path("03_module_trait", paste0("module_trait_heatmap_", config$tissue, ".pdf"))
cairo_pdf(pdf_path, width = max(8, length(pheno_cols) * 0.6), height = max(6, ncol(MEs) * 0.4))
print(p_mt)
dev.off()

write_xlsx(
  list(correlation = as_tibble(module_trait_cor, rownames = "module"),
       pvalue      = as_tibble(module_trait_pval, rownames = "module"),
       fdr         = as_tibble(module_trait_fdr, rownames = "module")),
  build_output_path("03_module_trait", paste0("module_trait_stats_", config$tissue, ".xlsx"))
)

# ---- 7b. Module eigengene delta vs. phenotype delta (POST - PRE) ----
# Unlike section 7's raw-value correlation, this correlates CHANGE SCORES:
# for each subject who has BOTH a CRC_T1 and CRC_T2 sample, delta_ME =
# ME(CRC_T2) - ME(CRC_T1) (computed via cancer_time pivot, since MEs
# genuinely differ per sample row). delta_pheno for each variable in
# config$delta_pheno_cols is post_<name> - pre_<name>, taken directly from
# your metadata's existing pre_/post_ columns (which are subject-level
# constants repeated across both of a subject's rows, NOT per-sample
# values) -- no cancer_time pivot needed on that side.
#
# This is a genuinely different question from section 7: "does the SIZE OF
# THE CHANGE in this module track the size of the change in this
# phenotype variable" rather than "does the module's raw level track the
# phenotype's raw level." Mixing a per-subject delta trait against
# per-sample (CTL+PRE+POST all mixed) raw MEs wouldn't align cleanly --
# both sides need to be the same per-subject delta quantity.
#
# STRUCTURALLY CRC-ONLY: only subjects with both a PRE and POST sample
# contribute a delta at all. CTL subjects (single timepoint) can never
# appear here, same restriction already established for years-since-chemo.
delta_modules <- setdiff(colnames(MEs), "grey")
delta_trait_long <- NULL  # stays NULL if delta_pheno_cols has no valid matches this run

build_subject_delta <- function(long_df, value_col, id_col_name) {
  # long_df must have: config$subject_col, config$group_col, and value_col
  wide <- long_df %>%
    dplyr::filter(.data[[config$group_col]] %in% c("CRC_T1", "CRC_T2")) %>%
    dplyr::select(subject = dplyr::all_of(config$subject_col),
                  time = dplyr::all_of(config$group_col),
                  value = dplyr::all_of(value_col)) %>%
    dplyr::distinct(subject, time, .keep_all = TRUE) %>%
    tidyr::pivot_wider(names_from = time, values_from = value)
  if (!all(c("CRC_T1", "CRC_T2") %in% names(wide))) {
    return(tibble::tibble(subject = character(0), delta = numeric(0)) %>%
             stats::setNames(c("subject", id_col_name)))
  }
  tibble::tibble(subject = wide$subject, delta = wide$CRC_T2 - wide$CRC_T1) %>%
    stats::setNames(c("subject", id_col_name))
}

# Module eigengene deltas -- one column per module, joined on subject
me_delta_list <- lapply(delta_modules, function(mod) {
  build_subject_delta(me_long %>% dplyr::filter(module == mod), "eigengene", mod)
})
me_delta <- Reduce(function(a, b) dplyr::full_join(a, b, by = "subject"), me_delta_list)

# Phenotype deltas: metadata already carries pre_<name>/post_<name> as
# subject-level constants repeated across BOTH a subject's CRC_T1 and
# CRC_T2 rows -- delta = post_<name> - pre_<name> directly, no pivot on
# cancer_time needed (unlike the module eigengene delta above). Dedup to
# one row per subject FIRST, or a subject with 2 rows would get counted
# twice in the correlation below.
meta_one_row_per_subject <- meta %>%
  dplyr::distinct(.data[[config$subject_col]], .keep_all = TRUE)

pheno_delta_list <- lapply(config$delta_pheno_cols, function(v) {
  pre_col  <- paste0("pre_", v)
  post_col <- paste0("post_", v)
  if (!pre_col %in% colnames(meta) || !post_col %in% colnames(meta)) {
    warning(sprintf("delta_pheno_cols entry '%s' -- couldn't find both '%s' and '%s' in metadata. Skipping.",
                    v, pre_col, post_col))
    return(NULL)
  }
  meta_one_row_per_subject %>%
    dplyr::transmute(
      subject = .data[[config$subject_col]],
      !!v := .data[[post_col]] - .data[[pre_col]]
    )
})
pheno_delta_list <- purrr::compact(pheno_delta_list)

if (length(pheno_delta_list) == 0) {
  warning("No valid delta_pheno_cols found in metadata -- section 7b skipped. ",
          "Update config$delta_pheno_cols with real column names and re-run from here.")
} else {
  pheno_delta <- Reduce(function(a, b) dplyr::full_join(a, b, by = "subject"), pheno_delta_list)
  
  delta_merged <- dplyr::inner_join(me_delta, pheno_delta, by = "subject")
  
  delta_pheno_names <- setdiff(names(pheno_delta), "subject")
  
  delta_me_mat    <- delta_merged %>% dplyr::select(dplyr::all_of(delta_modules)) %>% as.data.frame()
  delta_pheno_mat <- delta_merged %>% dplyr::select(dplyr::all_of(delta_pheno_names)) %>% as.data.frame()
  rownames(delta_me_mat) <- delta_merged$subject
  rownames(delta_pheno_mat) <- delta_merged$subject
  
  delta_trait_cor <- WGCNA::cor(delta_me_mat, delta_pheno_mat, use = "pairwise.complete.obs")
  
  # Per-column nSamples (same fix as section 7's module_trait_pval) -- a
  # delta variable with more missingness than another must not borrow the
  # full-matrix sample size for its p-value.
  n_per_delta_trait <- sapply(delta_pheno_mat, function(x) sum(!is.na(x)))
  delta_trait_pval <- delta_trait_cor
  for (tr in colnames(delta_trait_cor)) {
    delta_trait_pval[, tr] <- WGCNA::corPvalueStudent(delta_trait_cor[, tr], nSamples = n_per_delta_trait[tr])
  }
  delta_trait_fdr <- matrix(
    p.adjust(delta_trait_pval, method = config$fdr_method),
    nrow = nrow(delta_trait_pval), dimnames = dimnames(delta_trait_pval)
  )
  
  delta_trait_long <- tibble::as_tibble(delta_trait_cor, rownames = "module") %>%
    tidyr::pivot_longer(-module, names_to = "variable", values_to = "r") %>%
    dplyr::left_join(
      tibble::as_tibble(delta_trait_pval, rownames = "module") %>%
        tidyr::pivot_longer(-module, names_to = "variable", values_to = "p"),
      by = c("module", "variable")
    ) %>%
    dplyr::left_join(
      tibble::as_tibble(delta_trait_fdr, rownames = "module") %>%
        tidyr::pivot_longer(-module, names_to = "variable", values_to = "fdr"),
      by = c("module", "variable")
    ) %>%
    dplyr::mutate(sig = fdr < 0.05, n = n_per_delta_trait[variable])
  
  message(sprintf(
    "Module eigengene delta vs. phenotype delta: %d subjects with a CRC_T1+CRC_T2 pair contributed at least one delta variable.",
    dplyr::n_distinct(delta_merged$subject)
  ))
  
  write_xlsx(
    list(delta_trait_long = delta_trait_long),
    build_output_path("03_module_trait", paste0("module_delta_trait_", config$tissue, ".xlsx"))
  )
}

# ---- 8. ORA on module proteins ----
all_proteins <- colnames(expr_mat)

# TODO: confirm fromType matches your protein ID space (SYMBOL/UNIPROT/ENSEMBL)
id_map <- bitr(all_proteins, fromType = "UNIPROT", toType = "ENTREZID", OrgDb = org.Hs.eg.db) %>%
  distinct(UNIPROT, .keep_all = TRUE)

universe_entrez <- id_map$ENTREZID

run_module_ora <- function(module_name) {
  mod_proteins <- module_membership %>% filter(module == module_name) %>% pull(protein)
  mod_entrez <- id_map %>% filter(UNIPROT %in% mod_proteins) %>% pull(ENTREZID)
  if (length(mod_entrez) < 5) return(NULL)
  
  enrichGO(
    gene          = mod_entrez,
    universe      = universe_entrez,
    OrgDb         = org.Hs.eg.db,
    ont           = "BP",
    pAdjustMethod = config$fdr_method,
    pvalueCutoff  = config$ora_pvalue_cutoff,
    qvalueCutoff  = config$ora_qvalue_cutoff,
    readable      = TRUE
  )
}

# "grey" = unassigned proteins in WGCNA convention — excluded from ORA
module_names <- unique(module_membership$module) %>% setdiff("grey")
ora_results <- set_names(map(module_names, run_module_ora), module_names) %>% compact()

ora_table <- imap_dfr(ora_results, ~ as_tibble(.x@result) %>% dplyr::mutate(module = .y))

write_xlsx(
  c(list(all_modules = ora_table),
    set_names(map(ora_results, ~ as_tibble(.x@result)), names(ora_results))),
  build_output_path("04_ora", paste0("module_ora_", config$tissue, ".xlsx"))
)

walk(names(ora_results), function(m) {
  res <- ora_results[[m]]
  if (nrow(res@result) == 0) return(invisible(NULL))
  p <- dotplot(res, showCategory = 15) +
    labs(title = paste0(config$tissue, " — ", m, " module ORA (GO:BP)")) +
    theme_cr()
  pdf_path <- build_output_path("04_ora", "dotplots", paste0("ora_dotplot_", m, "_", config$tissue, ".pdf"))
  cairo_pdf(pdf_path, width = 8, height = 6)
  print(p)
  dev.off()
})

# ---- 8b. Module summary (one row per adjusted module) ----
top_term <- if (nrow(ora_table) > 0) {
  ora_table %>% dplyr::group_by(module) %>%
    dplyr::arrange(p.adjust, pvalue, dplyr::desc(Count), .by_group = TRUE) %>%
    dplyr::slice_head(n = 1) %>% dplyr::ungroup() %>%
    dplyr::transmute(module, top_GO_BP = Description, top_GO_BP_padj = p.adjust)
} else tibble(module = character(), top_GO_BP = character(), top_GO_BP_padj = numeric())

module_summary <- tibble(module = auc_module_order,
                         n_proteins = as.integer(table(module_colors)[auc_module_order])) %>%
  dplyr::left_join(module_overlap %>% dplyr::group_by(adjusted) %>%
                     dplyr::slice_max(n_proteins, n = 1, with_ties = FALSE) %>% dplyr::ungroup() %>%
                     dplyr::transmute(module = adjusted, main_unadjusted_module = unadjusted,
                                      pct_from_main_unadjusted = round(pct_of_adjusted)),
                   by = "module") %>%
  dplyr::left_join(preservation_stats %>% dplyr::select(module, Zsummary.pres), by = "module") %>%
  dplyr::left_join(me_blood_cor %>% dplyr::filter(version == "Blood-adjusted") %>%
                     dplyr::select(module, r_blood, r_blood_within), by = "module") %>%
  dplyr::left_join(module_auc %>% dplyr::filter(named_contrast == "Cancer") %>%
                     dplyr::transmute(module, AUC_CRCvCTL = auc, fdr_AUC_CRCvCTL = fdr), by = "module") %>%
  dplyr::left_join(module_auc %>% dplyr::filter(named_contrast == "Residual") %>%
                     dplyr::transmute(module, AUC_CRCRETvCTL = auc, fdr_AUC_CRCRETvCTL = fdr), by = "module") %>%
  dplyr::left_join(module_training_direction %>%
                     dplyr::transmute(module, training_prop_up = prop_up, fdr_training = fdr), by = "module") %>%
  dplyr::left_join(adjustment_diag %>%
                     dplyr::select(module, AUC_raw_CRCvCTL, direction_flip, slope_ratio_CTL_CRC,
                                   matched_raw_diff_CRCminusCTL), by = "module") %>%
  dplyr::left_join(top_term, by = "module")

write_xlsx(
  list(module_summary = module_summary,
       README = tibble(Note = c(
         sprintf("Muscle WGCNA on blood-adjusted data: limma::removeBatchEffect(covariates = %s, design = ~ %s). Soft power %d (unadjusted reference network: %d).",
                 config$blood_col, config$group_col, soft_power, soft_power_ref),
         "Module colours are the adjusted network's own; main_unadjusted_module = the unadjusted reference module sharing the most proteins.",
         "Zsummary.pres: preservation of the module in the CRC-only subset (>10 strong, 2-10 weak/moderate, <2 none).",
         "r_blood / r_blood_within: eigengene vs blood across all samples / after removing group means (~0 if the adjustment worked).",
         "AUC: > 0.5 = higher in CRC; Wilcoxon p, BH across modules within contrast. Training: per-subject signed-rank on delta ME, BH across modules.",
         "AUC_raw_CRCvCTL / direction_flip: same proteins' eigengene on raw data; flip = raw and adjusted AUC clearly on opposite sides of 0.5. Treat flipped CRC vs CTL results as not interpretable.",
         "slope_ratio_CTL_CRC: blood slope within CTL / within CRC (one pooled slope is used). matched_raw_diff: raw CRC - CTL among blood-matched samples.",
         "CAVEAT: blood ranges barely overlap between CTL and CRC; the adjustment extrapolates the within-group slope. Training does not depend on it.",
         paste("Generated by 01_wgcna_muscle.R on", Sys.Date())
       ))),
  build_output_path(paste0("module_summary_", config$tissue, ".xlsx"))
)

# ---- 9. Bundle for reporting ----
report_data <- list(
  config             = config,
  soft_power         = soft_power,
  net                = net,
  module_membership  = module_membership,
  kME                = kME,
  hub_proteins       = hub_proteins,
  preservation_stats = preservation_stats,
  mod_preservation   = mod_preservation,
  MEs                = MEs,
  me_long            = me_long,
  me_group_anova     = me_group_anova,
  me_group_pairwise  = me_group_pairwise,
  mc_long                  = mc_long,
  contrast_display_labels  = contrast_display_labels,
  contrast_definition      = contrast_definition,
  module_fry         = module_fry,
  limma_de           = limma_de,
  limma_rho          = limma_rho,
  mm_gs              = mm_gs,
  mm_gs_points       = mm_gs_points,
  module_trait_cor   = module_trait_cor,
  module_trait_pval  = module_trait_pval,
  module_trait_fdr   = module_trait_fdr,
  delta_trait_long   = delta_trait_long,
  ora_results        = ora_results,
  ora_table          = ora_table,
  module_auc         = module_auc,
  module_training_direction = module_training_direction,
  training_delta     = training_delta,
  # blood adjustment + unadjusted reference network (3b, 5d, 6g)
  protein_blood_r       = protein_blood_r,
  soft_power_ref        = soft_power_ref,
  net_ref               = net_ref,
  module_membership_ref = module_membership_ref,
  module_overlap        = module_overlap,
  MEs_ref               = MEs_ref,
  MEs_adj_raw           = MEs_adj_raw,
  me_blood_cor          = me_blood_cor,
  adjustment_diag       = adjustment_diag,
  module_summary        = module_summary
)
saveRDS(report_data, build_output_path(paste0("report_data_", config$tissue, ".rds")))

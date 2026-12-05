# === PROJECT: CR Proteomics - Muscle =============================
# === Script: Normalization Reports

# === PURPOSE: Generate QC reports, contaminant summaries, filter logs,
# outlier diagnostics, CV plots, and protein/sample assessments from
# the saved normalization report data.

# === INPUTS:  00_report_data.rds (from normalization script)
# === OUTPUTS (report_dir = b_reports/muscle), in pipeline order:
#   01_normalization_summary_muscle.pdf  p1: filtering, missingness, PCA raw/post
#                                        p2: outlier diagnostics
#   02_flagged_contaminants_muscle.xlsx  All + one tab per flag class
#   03_contamination_report_muscle.pdf   p1: blood/muscle marker %
#                                        p2: B:M ratio & blood_pct vs PC1 (raw/post)
#                                        p3: protein-blood association
#                                        p4: contaminant classification
#   04_detection_proportion_muscle.xlsx  All proteins + filter-sensitive tabs
#   05-07_ (proteoDA QC / norm reports, written by the normalization script)
#   08_cv_report_muscle.pdf              p1: pre-normalization, p2: normalized
# === OUTPUTS (data_dir = c_data/muscle):
#   03_normalization_data_muscle.xlsx    all data/summary tables (see README sheet)
#   sessionInfo_reports.txt

# --- 0: Setup ------------------------------------------------------------
setwd(rprojroot::find_rstudio_root_file())

if (!requireNamespace("pacman", quietly = TRUE)) install.packages("pacman")
pacman::p_load(proteoDA, readxl, readr, dplyr, tidyr, stringr, purrr, ggplot2,
               ggrepel, patchwork, org.Hs.eg.db, AnnotationDbi, tibble, ggpubr,
               Hmisc, ggnewscale, scales, vegan, writexl)

# Configuration
config <- list(
  report_data = "01_normalization/c_data/muscle/00_report_data.rds",
  report_dir  = "01_normalization/b_reports/muscle",
  data_dir    = "01_normalization/c_data/muscle"
)

dir.create(config$report_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(config$data_dir,   showWarnings = FALSE, recursive = TRUE)

# Color palette
colors <- list(
  red          = "#C0392B", red_light    = "#E6A19A", red_dark     = "#7B241C",
  blue         = "#2471A3", blue_light   = "#A9CCE3", blue_dark    = "#154360",
  green        = "#4E8B6F", green_light  = "#A9C9B8", green_dark   = "#2E5E4E",
  pink         = "#D98C9C", pink_light   = "#F2C6CF", pink_dark    = "#A65C6B",
  purple       = "#7B5EA7", purple_light = "#C5B4DD", purple_dark  = "#4A3A73",
  yellow       = "#D4A017", yellow_light = "#F1D77A", yellow_dark  = "#9A6F0A",
  orange       = "#C4693A", orange_light = "#E5A07B", orange_dark  = "#8A4321",
  aqua         = "#5DAFA3", aqua_light   = "#A9D6CF", aqua_dark    = "#3A7F76",
  brown        = "#8C5A3C", brown_light  = "#C7A189", brown_dark   = "#5A3A28",
  red_pale     = "#FADBD8", blue_pale    = "#D6EAF8",
  gray_light   = "#F5F5F5", gray         = "#9E9E9E", gray_dark    = "#4A4A4A",
  black        = "#000000", white        = "#FFFFFF"
)

# Shared border theme -- appended to every plot in this script so all
# panels get a consistent border regardless of which theme_minimal()/
# theme_void() base each individual plot uses.
panel_border_theme <- theme(
  panel.border = element_rect(colour = colors$gray_dark, fill = NA, linewidth = 0.6)
)

# --- 1: Load Data --------------------------------------------------------
report_data <- readRDS(config$report_data)

names(report_data)

flagged_hpa        <- report_data$flagged_hpa
flagged_keratin     <- report_data$flagged_keratin
flagged_blood       <- report_data$flagged_blood
marker_pct_df       <- report_data$marker_pct_df
sample_summary      <- report_data$sample_summary
outlier_diag        <- report_data$outlier_diag        # single tibble (no more per-dataset list)
outlier_pca         <- report_data$outlier_pca          # pca_res from outlier detection step
outlier_thresholds  <- report_data$outlier_thresholds   # list(miss_threshold, delta_threshold, delta_lower)
filter_log          <- report_data$filter_log
dal                 <- report_data$dal
dal_pre_outlier     <- report_data$dal_pre_outlier
annotation          <- dal$annotation
meta                <- dal$metadata
dal_raw             <- report_data$dal_raw
missingness_raw     <- report_data$missingness_raw
pca_raw             <- report_data$pca_raw
pca_postnorm        <- report_data$pca_postnorm

# Post-outlier-removal, pre-normalization snapshot -- saved as its own RDS
# in the normalization script (not carried in report_data)
dal_prenorm <- readRDS(file.path(config$data_dir, "00_DAList_pre_norm_muscle.rds"))

# Simple output path helper (kept for any ad hoc subfolder needs)
build_output_path <- function(nm, base_dir) {
  out_dir <- file.path(base_dir, nm)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  return(out_dir)
}

# Write a list of plots to one PDF, one plot per page (all pages share size)
save_multipage_pdf <- function(plots, filename, width, height) {
  path <- file.path(config$report_dir, filename)
  cairo_pdf(path, width = width, height = height, onefile = TRUE)
  on.exit(dev.off())
  walk(plots, print)
  cat(sprintf(" Saved: %s (%d pages)\n", filename, length(plots)))
}

# --- 1b: Removed Sample Set (for bolding flagged labels) ------------------

# Any sample present in raw data but absent from the final filtered/
# normalized DAList (captures both contaminant/B:M-filtered samples and
# consensus outliers, in one diff since there's now a single dal/dal_raw pair)
removed_samples <- setdiff(dal_raw$metadata$sample_id, dal$metadata$sample_id)

# Consensus outliers specifically (subset of removed_samples)
outlier_samples <- outlier_diag %>%
  filter(consensus_outlier) %>%
  pull(sample_id)

# Bold flagged sample IDs using base R plotmath expressions.
# (ggtext::element_markdown() cannot render markdown at angle != 0, so we use
# expression()/bquote() labels instead, which render bold + rotated natively.)
bold_flagged_labels <- function(x, flagged) {
  lapply(x, function(lbl) {
    if (lbl %in% flagged) bquote(bold(.(lbl))) else lbl
  })
}

# Relabel raw group values for display (underlying metadata untouched).
# NOTE: the normalization script now recodes "SURV" -> "CRC" in cancer_time
# (so raw values are CTL_T1 / CRC_T1 / CRC_T2, not CTL_T1/SURV_T1/SURV_T2) --
# updated to match.
recode_group_labels <- function(x) {
  dplyr::case_when(
    x == "CTL_T1" ~ "CTL",
    x == "CRC_T1" ~ "CRC_PRE",
    x == "CRC_T2" ~ "CRC_POST",
    TRUE          ~ x
  )
}

# --- 2: Flagged Contaminants ---------------------------------------------

flagged_contaminants_all <- bind_rows(flagged_hpa, flagged_blood) %>%
  group_by(gene) %>%
  summarise(
    protein       = dplyr::first(protein),
    gene          = dplyr::first(gene),
    description   = dplyr::first(description),
    in_hpa_muscle = dplyr::first(in_hpa_muscle),
    in_blood_blacklist = dplyr::first(in_blood_blacklist),
    .groups = "drop"
  )

# Single workbook: All (union of the three filtering flags) + one tab per
# flag class. Built from dal_raw$annotation (post-deduplication, carries every
# flag incl. blood_cor) so all tabs share one protein set and column layout.
contam_cols <- c("uniprot_id", "protein", "gene", "description", "Ensembl",
                 "n_seq", "sum_spectra", "comp1", "comp2", "comp3", "comp1_grouped",
                 "in_hpa_muscle", "is_keratin", "in_blood_blacklist",
                 "blood_cor", "is_blood_correlated")

contam_annot <- dal_raw$annotation %>%
  dplyr::select(all_of(contam_cols)) %>%
  mutate(
    # first filter hit, replaying the normalization filter order
    filtered_by = case_when(
      !in_hpa_muscle     ~ "HPA filter",
      is_keratin         ~ "Keratin filter",
      in_blood_blacklist ~ "Blood blacklist filter",
      TRUE               ~ NA_character_
    ),
    flag_sources = pmap_chr(
      list(!in_hpa_muscle, is_keratin, in_blood_blacklist, is_blood_correlated),
      function(h, k, b, bc) paste(c("HPA", "Keratin", "Blood blacklist",
                                    "Blood-correlated")[c(h, k, b, bc)],
                                  collapse = "; ")
    )
  ) %>%
  relocate(filtered_by, flag_sources, .after = description)

contam_tabs <- list(
  All              = contam_annot %>% filter(!is.na(filtered_by)) %>% arrange(filtered_by, gene),
  HPA              = contam_annot %>% filter(!in_hpa_muscle)       %>% arrange(gene),
  Keratin          = contam_annot %>% filter(is_keratin)           %>% arrange(gene),
  Blood_Blacklist  = contam_annot %>% filter(in_blood_blacklist)   %>% arrange(gene),
  Blood_Correlated = contam_annot %>% filter(is_blood_correlated)  %>% arrange(desc(blood_cor))
)

contam_readme <- tibble(
  Sheet = names(contam_tabs),
  n_proteins = map_int(contam_tabs, nrow),
  Description = c(
    "Union of the three filtering flags (HPA, keratin, blood blacklist). filtered_by = the filter that removed the protein (first hit in filter order HPA -> keratin -> blood blacklist); flag_sources = every flag the protein carries.",
    "Not detected in the HPA skeletal muscle reference (in_hpa_muscle = FALSE). Removed by the HPA filter.",
    "Keratins (gene ^KRT). Removed by the keratin filter if not already removed by HPA.",
    "Curated blood blacklist (in_blood_blacklist). Removed by the blood blacklist filter if not already removed upstream.",
    "Data-driven flag: Spearman r > 0.45 between raw log2 intensity and the ALB/HBB/HBA1 blood index (blood_cor). Informational only -- NOT used for filtering, so not included in All. Sorted by blood_cor."
  )
)

write_xlsx(c(list(README = contam_readme), contam_tabs),
           file.path(config$report_dir, "02_flagged_contaminants_muscle.xlsx"))
cat(" Saved: 02_flagged_contaminants_muscle.xlsx\n")

# --- 3a: Blood vs Muscle Intensity Plot -----------------------------------

marker_levels <- c("ALB", "HBB", "HBA1", "MB", "CKM")
marker_colors <- c(
  ALB  = colors$red_dark,
  HBB  = colors$red_light,
  HBA1 = colors$red,
  MB   = colors$aqua,
  CKM  = colors$aqua_dark
)

make_bm_plot <- function(marker_df, sample_ids, label, flagged_samples = character(0)) {
  df <- marker_df %>% filter(sample_id %in% sample_ids)
  
  label_df <- df %>%
    dplyr::select(sample_id, ALB_pct, HBB_pct, HBA1_pct, MB_pct, CKM_pct, B_M_ratio) %>%
    mutate(
      blood_total = ALB_pct + HBB_pct + HBA1_pct,
      total_pct   = blood_total + MB_pct + CKM_pct
    ) %>%
    arrange(desc(blood_total)) %>%
    mutate(sample_id = factor(sample_id, levels = unique(sample_id)))
  
  sample_order <- levels(label_df$sample_id)
  
  df %>%
    dplyr::select(sample_id, ALB_pct, HBB_pct, HBA1_pct, MB_pct, CKM_pct) %>%
    pivot_longer(-sample_id, names_to = "marker", values_to = "pct") %>%
    mutate(
      marker    = gsub("_pct", "", marker),
      marker    = factor(marker, levels = marker_levels),
      sample_id = factor(sample_id, levels = sample_order)
    ) %>%
    ggplot(aes(x = sample_id, y = pct, fill = marker)) +
    geom_col(width = 0.8) +
    scale_fill_manual(name = "Marker", values = marker_colors) +
    scale_x_discrete(labels = function(x) bold_flagged_labels(x, flagged_samples)) +
    geom_text(
      data        = label_df,
      aes(x = sample_id, y = total_pct, label = round(B_M_ratio, 2)),
      vjust       = -0.4,
      size        = 2.5,
      inherit.aes = FALSE
    ) +
    labs(
      x     = "Sample",
      y     = "% of total intensity",
      title = "Blood vs muscle marker % of total intensity"
    ) +
    theme_minimal(base_size = 11) +
    theme(
      axis.text.x     = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7),
      legend.position = "bottom"
    ) +
    panel_border_theme
}

p_bm <- make_bm_plot(marker_pct_df, dal_raw$metadata$sample_id, "muscle",
                     flagged_samples = removed_samples)
# -> page 1 of 03_contamination_report; marker_pct_df -> Blood_Contamination
#    sheet of 03_normalization_data

# --- 4: Filter Log & Filtered Protein List --------------------------------
# filter_log / filtered_proteins -> Protein_Filter_Log / Filtered_Proteins
# sheets of 03_normalization_data

kept_uniprots    <- rownames(dal$data)
removed_uniprots <- setdiff(dal_raw$annotation$uniprot_id, kept_uniprots)

# reason is assigned by replaying the normalization script's actual filter
# order (HPA -> keratin -> blood blacklist -> missingness), since a protein
# flagged by more than one criterion was only ever removed by whichever
# filter it hit first.
filtered_proteins <- dal_raw$annotation %>%
  filter(uniprot_id %in% removed_uniprots) %>%
  dplyr::select(uniprot_id, gene, description, in_hpa_muscle, is_keratin, in_blood_blacklist) %>%
  mutate(
    reason = case_when(
      !in_hpa_muscle      ~ "HPA filter",
      is_keratin          ~ "Keratin filter",
      in_blood_blacklist  ~ "Blood blacklist filter",
      TRUE                ~ "Missingness filter"
    )
  )

# --- 5: Filter Plots -----------------------------------------------------

make_filter_plot <- function(log, label) {
  log_plot <- log %>% filter(!is.na(n_after))
  ggplot(mutate(log_plot, step = factor(step, levels = step)),
         aes(x = step, y = n_after)) +
    geom_col(fill = colors$blue, width = 0.5) +
    geom_text(aes(label = n_after), vjust = -0.3, size = 3) +
    labs(x = NULL, y = "Number of Proteins",
         title = "Proteins Retained Through Filtering") +
    theme_minimal(base_size = 13) +
    theme(axis.text.x = element_text(angle = 25, hjust = 1)) +
    panel_border_theme
}

p_filter <- make_filter_plot(filter_log, "muscle")   # -> 01_normalization_summary p1

make_protein_missingness_plot <- function(df, label) {
  ggplot(df, aes(x = pct_missing)) +
    geom_histogram(binwidth = 5, boundary = 0, fill = colors$blue, color = "white") +
    labs(x = "% Missing", y = "Number of Proteins",
         title = "Per-Protein Missingness (Raw)") +
    theme_minimal(base_size = 13) +
    panel_border_theme
}

make_sample_missingness_plot <- function(df, label, flagged_samples = character(0)) {
  ggplot(df, aes(x = reorder(sample_id, n_missing), y = n_missing)) +
    geom_col(fill = colors$orange, width = 0.7) +
    scale_x_discrete(labels = function(x) bold_flagged_labels(x, flagged_samples)) +
    labs(x = "Sample", y = "Number of Missing Proteins",
         title = "Per-Sample Missingness (Raw, Pre-Normalization)") +
    theme_minimal(base_size = 11) +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6)) +
    panel_border_theme
}

make_pca_plot <- function(pca_res, meta, group_col, label, title_suffix, group_colors = NULL,
                          run_permanova = TRUE, permanova_permutations = 999) {
  var_explained <- round(summary(pca_res)$importance[2, 1:2] * 100, 1)
  pc_df <- as.data.frame(pca_res$x[, 1:2]) %>%
    rownames_to_column("sample_id") %>%
    left_join(meta %>% dplyr::select(sample_id, group = all_of(group_col)), by = "sample_id") %>%
    mutate(group = recode_group_labels(group))
  
  p <- ggplot(pc_df, aes(x = PC1, y = PC2, color = group)) +
    stat_ellipse(aes(fill = group), type = "norm", level = 0.95,
                 geom = "polygon", alpha = 0.12, color = NA, show.legend = FALSE) +
    geom_point(size = 3) +
    labs(x = sprintf("PC1 (%.1f%%)", var_explained[1]),
         y = sprintf("PC2 (%.1f%%)", var_explained[2]),
         title = title_suffix, color = NULL) +
    theme_minimal(base_size = 11) +
    panel_border_theme
  
  if (!is.null(group_colors)) {
    p <- p +
      scale_color_manual(values = group_colors) +
      scale_fill_manual(values = group_colors, guide = "none")
  }
  
  if (run_permanova) {
    perm_df <- as.data.frame(pca_res$x) %>%
      rownames_to_column("sample_id") %>%
      left_join(meta %>% dplyr::select(sample_id, group = all_of(group_col)), by = "sample_id") %>%
      mutate(group = recode_group_labels(group)) %>%
      filter(!is.na(group))
    
    permanova_label <- tryCatch({
      dist_mat <- vegan::vegdist(perm_df %>% dplyr::select(-sample_id, -group),
                                 method = "euclidean")
      
      set.seed(42)
      res <- vegan::adonis2(dist_mat ~ group, data = perm_df,
                            permutations = permanova_permutations)
      
      r2_val  <- round(res$R2[1], 3)
      p_val   <- res$`Pr(>F)`[1]
      p_label <- if (p_val < 0.001) "p < 0.001" else sprintf("p = %.3f", p_val)
      
      sprintf("PERMANOVA\nR\u00b2 = %.3f\n%s", r2_val, p_label)
    }, error = function(e) {
      message(sprintf("PERMANOVA failed for %s (%s): %s", label, title_suffix, e$message))
      NULL
    })
    
    if (!is.null(permanova_label)) {
      p <- p +
        annotate("label", x = -Inf, y = Inf, hjust = -0.05, vjust = 1.1,
                 label = permanova_label, size = 3, lineheight = 0.9,
                 color = colors$gray_dark, fill = colors$white,
                 label.size = 0.2)
    }
  }
  
  p
}

# measure / measure_label: sample-level blood column in marker_df to plot
# against PC1 (default B_M_ratio; also used for blood_pct)
make_bm_pca_combined <- function(pca_res, meta, marker_df, group_col, label, stage,
                                 group_colors = NULL,
                                 measure = "B_M_ratio", measure_label = "B:M Ratio") {

  pc1_df <- as.data.frame(pca_res$x[, 1, drop = FALSE]) %>%
    rownames_to_column("sample_id")

  df <- pc1_df %>%
    left_join(marker_df %>% dplyr::select(sample_id, value = all_of(measure)), by = "sample_id") %>%
    left_join(meta %>% dplyr::select(sample_id, group = all_of(group_col)), by = "sample_id") %>%
    mutate(group = recode_group_labels(group)) %>%
    filter(!is.na(value), !is.na(group))

  fmt_p <- function(p) ifelse(p < 0.001, "p < 0.001", sprintf("p = %.3f", p))

  overall_test  <- cor.test(df$PC1, df$value)
  overall_label <- sprintf("All: r = %.2f, %s", overall_test$estimate, fmt_p(overall_test$p.value))

  group_stats <- df %>%
    group_by(group) %>%
    filter(n() >= 3) %>%
    group_modify(~ {
      test <- cor.test(.x$PC1, .x$value)
      tibble(r = unname(test$estimate), p = test$p.value)
    }) %>%
    ungroup() %>%
    mutate(label_txt = sprintf("%s: r = %.2f, %s", group, r, fmt_p(p)))

  annotation_text <- paste(c(overall_label, group_stats$label_txt), collapse = "\n")

  p <- ggplot(df, aes(x = PC1, y = value)) +
    geom_point(aes(color = group), size = 2.2, alpha = 0.85) +
    geom_smooth(aes(color = group, fill = group), method = "lm", se = TRUE,
                linewidth = 0.7, alpha = 0.12) +
    geom_smooth(method = "lm", color = colors$black, fill = colors$black,
                se = TRUE, linewidth = 1.6, alpha = 0.15) +
    labs(x = "PC1", y = measure_label,
         title = sprintf("%s vs PC1 (%s)", measure_label, stage),
         color = NULL) +
    theme_minimal(base_size = 11) +
    panel_border_theme +
    annotate("label", x = -Inf, y = Inf, hjust = -0.05, vjust = 1.05,
             label = annotation_text, size = 2.8, lineheight = 0.95,
             color = colors$gray_dark, fill = colors$white, label.size = 0.2)
  
  if (!is.null(group_colors)) {
    p <- p +
      scale_color_manual(values = group_colors) +
      scale_fill_manual(values = group_colors, guide = "none")
  }
  
  p
}

# --- 6: Contaminant Classification Plot ----------------------------------

flagged_contaminants <- flagged_contaminants_all %>%
  mutate(
    contaminant_category = case_when(
      grepl("KERATIN|KRT",        description, ignore.case = TRUE) ~ "Keratins",
      grepl("SERUM|ALBUMIN",      description, ignore.case = TRUE) ~ "Serum Proteins",
      grepl("IMMUNOGLOBULIN|IGG", description, ignore.case = TRUE) ~ "Immunoglobulins",
      grepl("TRYP",               description, ignore.case = TRUE) ~ "Trypsins",
      grepl("HEMOGLOBIN",         description, ignore.case = TRUE) ~ "Hemoglobins",
      grepl("LIPOPROTEIN",        description, ignore.case = TRUE) ~ "Lipoproteins",
      TRUE                                                         ~ "Other"
    )
  )

contaminant_summary <- flagged_contaminants %>%
  count(contaminant_category) %>%
  mutate(percentage = round(n / sum(n) * 100, 1)) %>%
  arrange(contaminant_category)

p_contaminants <- ggplot(contaminant_summary,
                         aes(x = 2, y = n, fill = contaminant_category)) +
  geom_col(color = "white") +
  coord_polar(theta = "y") +
  xlim(c(0.5, 2.5)) +
  scale_fill_brewer(
    palette = "Set2",
    labels  = paste0(contaminant_summary$contaminant_category,
                     " (", contaminant_summary$percentage, "%)")
  ) +
  theme_void() +
  theme(
    legend.position = "right",
    legend.text     = element_text(size = 10),
    plot.title      = element_text(hjust = 0.5, size = 14, face = "bold")
  ) +
  panel_border_theme +
  labs(title = "Contaminant Classification by Type", fill = NULL)
# -> 03_contamination_report p4

# --- 7: Outlier Diagnostics ----------------------------------------------
# outlier_diag -> Outlier_Diagnostics sheet of 03_normalization_data;
# plots -> 01_normalization_summary p2

miss_threshold  <- outlier_thresholds$miss_threshold
delta_threshold <- outlier_thresholds$delta_threshold
delta_lower     <- outlier_thresholds$delta_lower

sample_medians <- outlier_diag$sample_median
global_median  <- median(sample_medians, na.rm = TRUE)
mad_val        <- mad(sample_medians, na.rm = TRUE)

# A: Paired missingness
p1 <- ggplot(outlier_diag %>% filter(!is.na(delta_missing)),
             aes(x = pct_missing, y = delta_missing)) +
  geom_point(aes(color = consensus_outlier), size = 3) +
  geom_hline(yintercept = c(delta_lower, delta_threshold),
             linetype = "dashed", color = "red", alpha = 0.5) +
  geom_vline(xintercept = miss_threshold,
             linetype = "dashed", color = "red", alpha = 0.5) +
  scale_color_manual(values = c("FALSE" = "gray40", "TRUE" = "red")) +
  labs(x = "% Missing", y = "Delta Missing (T2 − T1)",
       title = "A: Paired Missingness") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "none") +
  panel_border_theme

# B: PCA Mahalanobis
var_explained <- round(summary(outlier_pca)$importance[2, 1:2] * 100, 1)
pc_df <- as.data.frame(outlier_pca$x[, 1:2]) %>%
  rownames_to_column("sample_id") %>%
  left_join(outlier_diag %>% dplyr::select(sample_id, consensus_outlier), by = "sample_id")

p2 <- ggplot(pc_df, aes(x = PC1, y = PC2)) +
  geom_point(aes(color = consensus_outlier), size = 3) +
  scale_color_manual(values = c("FALSE" = "gray40", "TRUE" = "red")) +
  labs(x = sprintf("PC1 (%.1f%%)", var_explained[1]),
       y = sprintf("PC2 (%.1f%%)", var_explained[2]),
       title = "B: PCA Outliers (Mahalanobis)") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "none") +
  panel_border_theme

# C: MAD intensity
p3 <- ggplot(outlier_diag, aes(x = reorder(sample_id, sample_median), y = sample_median)) +
  geom_point(aes(color = consensus_outlier), size = 2.5) +
  geom_hline(yintercept = global_median, color = "black") +
  geom_hline(yintercept = global_median + c(-3, 3) * mad_val,
             linetype = "dashed", color = "red", alpha = 0.5) +
  scale_color_manual(values = c("FALSE" = "gray40", "TRUE" = "red")) +
  labs(x = "Sample", y = "Median log2 intensity",
       title = "C: MAD Intensity Outliers") +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 6),
        legend.position = "none") +
  panel_border_theme

p_outliers <- (p1 + p2) / p3 +
  plot_annotation(title = "Outlier Diagnostics",
                  theme = theme(plot.title = element_text(size = 16, face = "bold")))

# --- 8: CV Assessment ----------------------------------------------------

build_cv_data <- function(data, annot, meta) {
  
  # group_map tags every sample with BOTH its cancer_time-derived group
  # (CTL / CRC_PRE / CRC_POST) and its supp_time-derived group
  # (CRE_PRE / CRE_POST / PLA_PRE / PLA_POST) in one pass -- with a single
  # DAList there's no more separate CRE/SURV object to pull these from.
  group_map <- bind_rows(
    meta %>% filter(cancer == "CTL")          %>% mutate(group = "CTL"),
    meta %>% filter(cancer_time == "CRC_T1")  %>% mutate(group = "CRC_PRE"),
    meta %>% filter(cancer_time == "CRC_T2")  %>% mutate(group = "CRC_POST"),
    meta %>% filter(supp_time   == "CRE_T1")  %>% mutate(group = "CRE_PRE"),
    meta %>% filter(supp_time   == "CRE_T2")  %>% mutate(group = "CRE_POST"),
    meta %>% filter(supp_time   == "PLA_T1")  %>% mutate(group = "PLA_PRE"),
    meta %>% filter(supp_time   == "PLA_T2")  %>% mutate(group = "PLA_POST")
  ) %>%
    dplyr::select(sample_id, group) %>%
    filter(!is.na(group))
  
  rn   <- rownames(data)
  data <- as.data.frame(base::apply(data, 2, as.numeric))
  rownames(data) <- rn
  
  data %>%
    rownames_to_column("uniprot_id") %>%
    left_join(annot %>% dplyr::select(uniprot_id, gene), by = "uniprot_id") %>%
    filter(!is.na(gene)) %>%
    dplyr::select(gene, any_of(group_map$sample_id)) %>%
    pivot_longer(-gene, names_to = "sample_id", values_to = "intensity") %>%
    left_join(group_map, by = "sample_id", relationship = "many-to-many") %>%
    filter(!is.na(group), !is.na(intensity)) %>%
    group_by(gene, group) %>%
    summarise(
      mean_int = mean(intensity, na.rm = TRUE),
      sd_int   = sd(intensity,   na.rm = TRUE),
      n        = sum(!is.na(intensity)),
      cv       = (sd_int / mean_int) * 100,
      .groups  = "drop"
    ) %>%
    filter(mean_int > 0, n >= 3)
}

# One build per data stage -- each already carries both the cancer_time
# and supp_time group tags, so SURV-side and CRE/PLA-side panels below are
# just different filters on the same three data frames.
cv_df_raw     <- build_cv_data(dal_raw$data,     dal_raw$annotation,     dal_raw$metadata)
cv_df_prenorm <- build_cv_data(dal_prenorm$data, dal_prenorm$annotation, dal_prenorm$metadata)
cv_df_norm    <- build_cv_data(dal$data,         dal$annotation,         dal$metadata)

make_cv_scatter <- function(cv_wide, x_group, y_group,
                            n_label   = 20,
                            delta_col = NULL,
                            label     = NULL) {
  
  missing <- setdiff(c(x_group, y_group), colnames(cv_wide))
  if (length(missing) > 0) stop("Groups not found in cv_wide: ", paste(missing, collapse = ", "))
  
  if (is.null(delta_col)) {
    delta_col <- paste0("cv_delta_", x_group, "v", y_group)
    cv_wide   <- cv_wide %>%
      mutate(!!delta_col := .data[[y_group]] - .data[[x_group]])
  }
  
  df        <- cv_wide %>% filter(!is.na(.data[[x_group]]), !is.na(.data[[y_group]]))
  cor_test  <- cor.test(df[[x_group]], df[[y_group]])
  r_val     <- unname(cor_test$estimate)
  p_val     <- cor_test$p.value
  p_label   <- if (p_val < 0.001) "p < 0.001" else sprintf("p = %.3f", p_val)
  delta_lim <- max(abs(df[[delta_col]]), na.rm = TRUE)
  df_label  <- df %>% slice_max(abs(.data[[delta_col]]), n = n_label)
  
  ggplot(df, aes(x = .data[[x_group]], y = .data[[y_group]],
                 colour = .data[[delta_col]])) +
    geom_abline(slope = 1, intercept = 0,
                linetype = "dotted", colour = "grey40", linewidth = 0.6) +
    geom_point(size = 1.8, alpha = 0.8) +
    geom_smooth(method = "lm", colour = colors$black, fill = "grey80",
                alpha = 0.15, linewidth = 0.8) +
    geom_text_repel(
      data          = df_label,
      aes(label     = gene),
      colour        = "black",
      fontface      = "bold",
      size          = 2.8,
      max.overlaps  = Inf,
      box.padding   = 0.4,
      point.padding = 0.2,
      segment.color = "grey60",
      segment.size  = 0.3,
      show.legend   = FALSE,
      seed          = 42
    ) +
    scale_colour_gradientn(
      colours = c(colors$purple_dark, colors$purple, colors$orange,
                  colors$yellow, colors$orange, colors$purple, colors$purple_dark),
      values  = scales::rescale(c(-delta_lim, -delta_lim * 0.5, -delta_lim * 0.15,
                                  0,
                                  delta_lim * 0.15, delta_lim * 0.5, delta_lim)),
      limits  = c(-delta_lim, delta_lim),
      name    = sprintf("\u0394CV\n(%s \u2212 %s)", y_group, x_group)
    ) +
    annotate("label", x = -Inf, y = Inf, hjust = -0.05, vjust = 1.1,
             label = sprintf("r = %.2f\n%s", r_val, p_label),
             size = 3.2, lineheight = 0.95, fontface = "bold",
             colour = colors$gray_dark, fill = colors$white, label.size = 0.2) +
    labs(
      x        = bquote(CV[.(x_group)]~"(%)"),
      y        = bquote(CV[.(y_group)]~"(%)"),
      title    = sprintf("Per-protein CV: %s vs %s", x_group, y_group),
      subtitle = sprintf("%s", label)
    ) +
    theme_minimal() +
    panel_border_theme
}

ALL_GROUPS <- c("CTL", "CRC_PRE", "CRC_POST",
                "CRE_PRE", "CRE_POST", "PLA_PRE", "PLA_POST")

build_cv_wide_with_deltas <- function(cv_df) {
  cv_df %>%
    filter(group %in% ALL_GROUPS) %>%
    dplyr::select(gene, group, cv) %>%
    pivot_wider(names_from = group, values_from = cv) %>%
    mutate(
      cv_delta_t1vt2   = CRC_POST - CRC_PRE,
      cv_delta_t1vctl  = CRC_PRE  - CTL,
      cv_delta_t2vctl  = CRC_POST - CTL,
      cv_delta_ct1vct2 = CRE_POST - CRE_PRE,
      cv_delta_pt1vpt2 = PLA_POST - PLA_PRE,
      cv_delta_ct1vpt1 = CRE_PRE  - PLA_PRE,
      cv_delta_ct2vpt2 = CRE_POST - PLA_PRE
    )
}

cv_norm <- build_cv_wide_with_deltas(cv_df_norm)
cv_raw  <- build_cv_wide_with_deltas(cv_df_raw)

# CV violin plot
GROUP_COLOURS <- c(
  CTL      = colors$green,
  CRC_PRE  = colors$purple,
  CRC_POST = colors$orange,
  CRE_PRE  = colors$purple_light,
  CRE_POST = colors$orange_light,
  PLA_PRE  = colors$purple_dark,
  PLA_POST = colors$orange_dark
)

GROUPS_SURV <- c("CTL", "CRC_PRE", "CRC_POST")
GROUPS_CRE  <- c("CRE_PRE", "CRE_POST", "PLA_PRE", "PLA_POST")

compute_cv_summary_stats <- function(df, groups, n_boot = 2000) {
  df <- df %>% filter(group %in% groups, !is.na(cv))
  
  pooled_skew <- with(df, mean((cv - mean(cv))^3) / sd(cv)^3)
  use_median  <- abs(pooled_skew) > 1
  
  cat(sprintf("  CV summary stat: pooled skewness = %.2f -> using %s \u00b1 95%% CI\n",
              pooled_skew, ifelse(use_median, "Median (bootstrap)", "Mean (normal-theory)")))
  
  set.seed(42)
  df %>%
    group_by(group) %>%
    group_modify(~ {
      x <- .x$cv
      n <- length(x)
      
      if (use_median) {
        boot_medians <- replicate(n_boot, median(sample(x, n, replace = TRUE)))
        tibble(
          n = n, stat_type = "Median",
          estimate = median(x),
          ci_lower = quantile(boot_medians, 0.025, names = FALSE),
          ci_upper = quantile(boot_medians, 0.975, names = FALSE),
          y_max = max(x)
        )
      } else {
        ci <- Hmisc::smean.cl.normal(x, conf.int = 0.95)
        tibble(
          n = n, stat_type = "Mean",
          estimate = ci[["Mean"]],
          ci_lower = ci[["Lower"]],
          ci_upper = ci[["Upper"]],
          y_max = max(x)
        )
      }
    }) %>%
    ungroup()
}

make_cv_violin <- function(cv_df, groups, label, n_boot = 2000) {
  df <- cv_df %>%
    filter(group %in% groups) %>%
    mutate(group = factor(group, levels = groups))
  
  stats_df <- compute_cv_summary_stats(df, groups, n_boot = n_boot) %>%
    mutate(group = factor(group, levels = groups))
  
  y_range  <- diff(range(df$cv, na.rm = TRUE))
  stats_df <- stats_df %>%
    mutate(
      label_y   = y_max + y_range * 0.08,
      label_txt = sprintf("%.1f [%.1f\u2013%.1f]",
                          estimate, ci_lower, ci_upper)
    )
  
  ggplot(df, aes(x = group, y = cv, fill = group, color = group)) +
    geom_violin(alpha = 0.5, linewidth = 0.5, trim = FALSE) +
    geom_boxplot(width = 0.15, alpha = 0.8, linewidth = 0.5,
                 outlier.shape = NA, colour = colors$gray_dark) +
    geom_label(
      data        = stats_df,
      aes(x = group, y = label_y, label = label_txt),
      inherit.aes = FALSE,
      size        = 2.8, lineheight = 0.9, fontface = "bold",
      color       = colors$gray_dark, fill = colors$white, label.size = 0.2
    ) +
    scale_fill_manual(values   = GROUP_COLOURS[groups], guide = "none") +
    scale_colour_manual(values = GROUP_COLOURS[groups], guide = "none") +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0.02, 0.2))) +
    labs(x = NULL, y = "CV (%)", title = "Per-protein CV by group", subtitle = label) +
    theme_minimal() +
    panel_border_theme
}

# --- 8b: Combined CV Report (one page per data stage) ---------------------
# Each page: the stage's two scatter plots (PRE vs CTL, PRE vs POST) side by
# side above the stage's SURV-group and CRE/PLA-group violins.
# NOTE: the "raw" scatter data (dal_raw, pre-filtering) and the
# "pre-normalization" violin data (dal_prenorm, post-filtering/
# pre-normalization) are paired here as the two "before normalization"
# views, but come from two distinct upstream objects -- flagging in case
# an exact-object match matters more than the conceptual pairing.

make_cv_report <- function(cv_wide, cv_violin_df, stage_label, scatter_label,
                           n_label, page_title) {

  p_scatter_ctl <- make_cv_scatter(cv_wide, "CRC_PRE", "CTL",
                                   delta_col = "cv_delta_t1vctl",
                                   label = scatter_label, n_label = n_label)
  p_scatter_post <- make_cv_scatter(cv_wide, "CRC_PRE", "CRC_POST",
                                    delta_col = "cv_delta_t1vt2",
                                    label = scatter_label, n_label = n_label)
  p_violin_surv <- make_cv_violin(cv_violin_df, GROUPS_SURV,
                                  sprintf("CTL / CRC, %s", stage_label))
  p_violin_cre  <- make_cv_violin(cv_violin_df, GROUPS_CRE,
                                  sprintf("CRE / PLA, %s", stage_label))

  (p_scatter_ctl + p_scatter_post) / (p_violin_surv + p_violin_cre) +
    plot_annotation(title = page_title,
                    theme = theme(plot.title = element_text(size = 16, face = "bold")))
}

cv_report_pages <- list(
  make_cv_report(cv_raw, cv_df_prenorm,
                 stage_label = "pre-normalization", scatter_label = "raw",
                 n_label = 30, page_title = "Per-protein CV: Pre-Normalization"),
  make_cv_report(cv_norm, cv_df_norm,
                 stage_label = "normalized", scatter_label = "normalized",
                 n_label = 30, page_title = "Per-protein CV: Normalized")
)

save_multipage_pdf(cv_report_pages, "08_cv_report_muscle.pdf", width = 13, height = 13)

# --- 9: Protein Assessment -----------------------------------------------

miss_pct_final <- rowMeans(is.na(dal$data))
protein_summary <- tibble(
  Total      = nrow(dal$data),
  Complete   = sum(miss_pct_final == 0),
  Incomplete = sum(miss_pct_final > 0)
)

print(protein_summary)   # -> Final_Protein_Summary sheet of 03_normalization_data

# --- 9b: Protein-Blood Association ----------------------------------------
# Per protein: Spearman r between normalized log2 abundance (final dal,
# pre-imputation) and each sample-level blood measure.
#   <measure>_r_raw    : across all samples
#   <measure>_r_within : protein and blood measure each centered on their
#                        cancer_time group mean first, so group differences
#                        (incl. biopsy method) can't create the correlation
# Descriptive only -- paired T1/T2 samples aren't independent, so no p-values.
# B_M_ratio note: the muscle markers (MB, CKM) and proteins co-varying with
# them correlate with B_M_ratio partly by construction (ratio denominator).

blood_assoc_cols    <- c("blood_pct", "B_M_ratio")
blood_assoc_min_obs <- 10

compute_blood_assoc <- function(dal, blood_cols, adj_group = "cancer_time", min_obs = 10) {
  expr <- as.matrix(dal$data)
  storage.mode(expr) <- "numeric"
  meta <- dal$metadata
  stopifnot(all(colnames(expr) == meta$sample_id))
  stopifnot(all(blood_cols %in% colnames(meta)))
  
  grp <- factor(meta[[adj_group]])
  center_by_group <- function(x, g) x - ave(x, g, FUN = function(v) mean(v, na.rm = TRUE))
  expr_c <- t(apply(expr, 1, center_by_group, g = grp))
  n_obs  <- rowSums(!is.na(expr))
  
  out <- tibble(uniprot_id = rownames(expr), n_obs = n_obs) %>%
    left_join(dal$annotation %>% dplyr::select(uniprot_id, gene, description),
              by = "uniprot_id")
  
  for (bc in blood_cols) {
    b <- meta[[bc]]
    r_raw    <- as.vector(cor(t(expr), b, method = "spearman",
                              use = "pairwise.complete.obs"))
    r_within <- as.vector(cor(t(expr_c), center_by_group(b, grp), method = "spearman",
                              use = "pairwise.complete.obs"))
    r_raw[n_obs < min_obs]    <- NA
    r_within[n_obs < min_obs] <- NA
    out[[paste0(bc, "_r_raw")]]    <- r_raw
    out[[paste0(bc, "_r_within")]] <- r_within
  }
  out
}

protein_blood_assoc <- compute_blood_assoc(dal, blood_assoc_cols,
                                           min_obs = blood_assoc_min_obs) %>%
  arrange(desc(blood_pct_r_within))
# -> Protein_Blood_Association sheet of 03_normalization_data

blood_assoc_long <- protein_blood_assoc %>%
  pivot_longer(matches("_r_(raw|within)$"),
               names_to = c("measure", "type"),
               names_pattern = "(.*)_r_(raw|within)$",
               values_to = "r") %>%
  filter(!is.na(r))

p_blood_assoc <- ggplot(blood_assoc_long, aes(x = r, fill = type)) +
  geom_histogram(binwidth = 0.05, boundary = 0, position = "identity", alpha = 0.55) +
  geom_vline(xintercept = c(-0.35, 0.35), linetype = "dashed", color = colors$gray_dark) +
  facet_wrap(~ measure) +
  scale_fill_manual(values = c(raw = colors$gray, within = colors$red),
                    labels = c(raw = "All samples", within = "Within group")) +
  labs(x = "Spearman r with blood measure", y = "Number of proteins", fill = NULL,
       title = "Protein association with blood content",
       subtitle = "Final normalized data (pre-imputation); dashed lines = |r| = 0.35") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom") +
  panel_border_theme
# -> 03_contamination_report p3

cat(sprintf(" Proteins with blood_pct_r_within > 0.35: %d of %d\n",
            sum(protein_blood_assoc$blood_pct_r_within > 0.35, na.rm = TRUE),
            nrow(protein_blood_assoc)))
cat(" Top 20 by blood_pct_r_within:\n")
print(protein_blood_assoc %>%
        dplyr::select(gene, n_obs, blood_pct_r_within, blood_pct_r_raw) %>%
        head(20))

# --- 10: Sample Assessment -----------------------------------------------

compute_sample_report <- function(meta) {
  
  paired_subjects <- meta %>% count(pid) %>% filter(n == 2) %>% nrow()
  paired_cre      <- meta %>% filter(supp == "CRE") %>% count(pid) %>% filter(n == 2) %>% nrow()
  paired_pla      <- meta %>% filter(supp == "PLA") %>% count(pid) %>% filter(n == 2) %>% nrow()
  unpaired        <- meta %>% count(pid) %>% filter(n == 1) %>% nrow()
  
  t1_count <- sum(meta$timepoint == "T1", na.rm = TRUE)
  t2_count <- sum(meta$timepoint == "T2", na.rm = TRUE)
  
  tibble(
    total_samples = nrow(meta),
    # NOTE: "cancer" values are now "CRC"/"CTL" (renamed from "SURV" in the
    # normalization script) -- updated from n_SURV to n_CRC to match.
    n_CRC        = sum(meta$cancer == "CRC", na.rm = TRUE),
    n_CTL        = sum(meta$cancer == "CTL", na.rm = TRUE),
    n_CRE        = sum(meta$supp   == "CRE", na.rm = TRUE),
    n_PLA        = sum(meta$supp   == "PLA", na.rm = TRUE),
    n_male       = sum(meta$sex    == "Male",   na.rm = TRUE),
    n_female     = sum(meta$sex    == "Female", na.rm = TRUE),
    n_T1         = t1_count,
    n_T2         = t2_count,
    n_CRE_T1     = sum(meta$supp_time   == "CRE_T1",  na.rm = TRUE),
    n_CRE_T2     = sum(meta$supp_time   == "CRE_T2",  na.rm = TRUE),
    n_PLA_T1     = sum(meta$supp_time   == "PLA_T1",  na.rm = TRUE),
    n_PLA_T2     = sum(meta$supp_time   == "PLA_T2",  na.rm = TRUE),
    n_male_T1    = sum(meta$sex_time    == "Male_T1",   na.rm = TRUE),
    n_male_T2    = sum(meta$sex_time    == "Male_T2",   na.rm = TRUE),
    n_female_T1  = sum(meta$sex_time    == "Female_T1", na.rm = TRUE),
    n_female_T2  = sum(meta$sex_time    == "Female_T2", na.rm = TRUE),
    n_paired     = paired_subjects,
    n_paired_CRE = paired_cre,
    n_paired_PLA = paired_pla,
    n_unpaired   = unpaired,
    n_T1_only    = t1_count - paired_subjects,
    n_T2_only    = t2_count - paired_subjects
  )
}

sample_report <- compute_sample_report(dal$metadata)
print(sample_report)   # -> Final_Sample_Summary sheet of 03_normalization_data

# --- 11: Combined Normalization Summary -----------------------------------
cat("\n>> 11 - Combined normalization summary\n")

pca_group_colors <- c(
  CTL      = colors$green,
  CRC_PRE  = colors$purple,
  CRC_POST = colors$orange
)

p_protmiss   <- make_protein_missingness_plot(missingness_raw$protein_missing, "muscle")
p_samplemiss <- make_sample_missingness_plot(missingness_raw$sample_missing, "muscle",
                                             flagged_samples = removed_samples)
p_pca_raw    <- make_pca_plot(pca_raw, dal_raw$metadata, "cancer_time", "muscle",
                              "PCA — Raw", group_colors = pca_group_colors)
p_pca_norm   <- make_pca_plot(pca_postnorm, dal$metadata, "cancer_time", "muscle",
                              "PCA — Post-Normalization", group_colors = pca_group_colors)

# Page 1: filtering, missingness, PCA; page 2: outlier diagnostics
combined <- (p_filter + p_protmiss) /
  (p_pca_raw + p_pca_norm) /
  p_samplemiss +
  plot_layout(heights = c(1, 1, 1)) +
  plot_annotation(title = "Normalization Summary",
                  theme = theme(plot.title = element_text(size = 16, face = "bold")))

save_multipage_pdf(list(combined, p_outliers),
                   "01_normalization_summary_muscle.pdf", width = 14, height = 18)

# --- 12: Contamination Report ----------------------------------------------
cat("\n>> 12 - Contamination report\n")

# Sample-level blood measure vs PC1, raw and post-normalization
blood_pc1_specs <- list(
  list(measure = "B_M_ratio", measure_label = "B:M Ratio"),
  list(measure = "blood_pct", measure_label = "Blood % of Total Intensity")
)

blood_pc1_plots <- map(blood_pc1_specs, function(s) {
  list(
    raw  = make_bm_pca_combined(pca_raw, dal_raw$metadata,
                                marker_pct_df, group_col = "cancer_time",
                                label = "muscle", stage = "Raw",
                                group_colors = pca_group_colors,
                                measure = s$measure, measure_label = s$measure_label),
    norm = make_bm_pca_combined(pca_postnorm, dal$metadata,
                                marker_pct_df, group_col = "cancer_time",
                                label = "muscle", stage = "Post-Normalization",
                                group_colors = pca_group_colors,
                                measure = s$measure, measure_label = s$measure_label)
  )
})

p_blood_pc1 <- (blood_pc1_plots[[1]]$raw + blood_pc1_plots[[1]]$norm) /
  (blood_pc1_plots[[2]]$raw + blood_pc1_plots[[2]]$norm) +
  plot_annotation(title = "Blood Content vs PC1",
                  theme = theme(plot.title = element_text(size = 16, face = "bold")))

save_multipage_pdf(
  list(p_bm, p_blood_pc1, p_blood_assoc, p_contaminants),
  "03_contamination_report_muscle.pdf", width = 14, height = 11
)

# --- 12b: Detection Proportion Workbook ------------------------------------
cat("\n>> 12b - Detection proportion workbook\n")

stopifnot("detection_proportion missing from report_data -- re-run 01_normalization_muscle_FINAL.R" =
            !is.null(report_data$detection_proportion))

detection_readme <- tibble(
  Sheet = c("All_Proteins", "Filter_Sensitive"),
  n_proteins = c(nrow(report_data$detection_proportion),
                 nrow(report_data$detection_filter_sensitive)),
  Description = c(
    "Per-protein detection counts/proportions by cancer_time group (after contaminant + B:M filtering, before the missingness filter), with pass/fail for >=50% in every group vs >=5 in any group, and detection_category.",
    "Proteins where the two missingness rules disagree (filter_disagreement = TRUE), sorted by detection_range."
  )
)

write_xlsx(list(README           = detection_readme,
                All_Proteins     = report_data$detection_proportion,
                Filter_Sensitive = report_data$detection_filter_sensitive),
           file.path(config$report_dir, "04_detection_proportion_muscle.xlsx"))
cat(" Saved: 04_detection_proportion_muscle.xlsx\n")

# --- 13: Combined Normalization Data Excel ---------------------------------
cat("\n>> 13 - Combined normalization_data.xlsx\n")

norm_config <- report_data$config   # config saved by the normalization script (has bm_thresh etc.)

# Sheet 2: raw, pre-filtered, pre-normalized annotated data matrix
raw_matrix_export <- bind_cols(
  dal_raw$annotation %>%
    dplyr::select(uniprot_id, protein, gene, description, any_of("Ensembl")),
  dal_raw$data
)

# Sheet 3: raw data summary (proteins + samples broken down by group)
raw_data_summary <- sample_summary %>%
  mutate(
    total_proteins = nrow(dal_raw$data),
    total_samples  = nrow(dal_raw$metadata)
  ) %>%
  relocate(total_proteins, total_samples, .before = 1)

# Sheet 4: final normalized annotated data matrix
normalized_matrix_export <- bind_cols(
  dal$annotation %>%
    dplyr::select(uniprot_id, protein, gene, description, any_of("Ensembl")),
  dal$data
)

# Sheet 7: sample-level filtering summary (mirrors filter_log, but for samples)
sample_filter_log <- tibble(
  step     = c("Raw input", "B:M ratio filter", "Outlier removal"),
  n_before = c(NA_integer_, nrow(dal_raw$metadata), nrow(dal_pre_outlier$metadata)),
  n_after  = c(nrow(dal_raw$metadata), nrow(dal_pre_outlier$metadata), nrow(dal$metadata))
) %>%
  mutate(
    n_removed    = n_before - n_after,
    pct_retained = round(n_after / nrow(dal_raw$metadata) * 100, 1)
  )

# Sheet 8: samples removed + reason (B:M ratio filter vs consensus outlier)
bm_removed_ids      <- setdiff(dal_raw$metadata$sample_id, dal_pre_outlier$metadata$sample_id)
outlier_removed_ids <- setdiff(dal_pre_outlier$metadata$sample_id, dal$metadata$sample_id)

sample_removed_reasons <- bind_rows(
  dal_raw$metadata %>%
    filter(sample_id %in% bm_removed_ids) %>%
    dplyr::select(sample_id, B_M_ratio) %>%
    mutate(
      reason = "B:M ratio filter",
      detail = sprintf("B:M ratio = %.2f (threshold = %s)", B_M_ratio, norm_config$bm_thresh)
    ),
  outlier_diag %>%
    filter(sample_id %in% outlier_removed_ids) %>%
    dplyr::select(sample_id, pct_missing, delta_missing, mahal_dist, sample_median, n_flags) %>%
    mutate(
      reason = "Consensus outlier",
      detail = sprintf("n_flags = %d of 3 (missingness/PCA/MAD)", n_flags)
    )
) %>%
  dplyr::select(sample_id, reason, detail, everything())

# README sheet -- describes every other sheet, in the order they appear in the workbook
readme <- tibble(
  Sheet = c(
    "Raw_Data_Matrix", "Raw_Data_Summary", "Normalized_Data_Matrix",
    "Blood_Contamination","Protein_Blood_Association", "Protein_Filter_Log", "Filtered_Proteins",
    "Sample_Filter_Log", "Samples_Removed", "Outlier_Diagnostics",
    "Final_Sample_Summary", "Final_Protein_Summary"
  ),
  Description = c(
    "Raw, pre-filtered, pre-normalized annotated protein x sample intensity matrix (all proteins, all samples as loaded).",
    "Raw sample counts broken down by cancer / supp / timepoint / cancer_time / supp_time group, plus total raw protein and sample counts.",
    "Final filtered and normalized annotated protein x sample intensity matrix used for downstream analyses.",
    "Per-sample blood vs. muscle marker intensity breakdown (ALB, HBB, HBA1, MB, CKM), blood/muscle % of total intensity, and B:M ratio.",
    "Per-protein Spearman correlation between final normalized log2 abundance (pre-imputation) and each sample-level blood measure (blood_pct, B_M_ratio). _r_raw = across all samples; _r_within = after centering protein and blood measure on cancer_time group means, so between-group differences cannot create the correlation. Descriptive only (paired samples not independent). Sorted by blood_pct_r_within.",
    "Protein-level filtering log: number of proteins retained/removed at each filtering step (HPA, keratin, blood blacklist, missingness).",
    "Proteins removed during filtering, with the reason (HPA filter, Keratin filter, Blood blacklist filter, or Missingness filter).",
    "Sample-level filtering summary: number of samples retained/removed at each stage (raw input, B:M ratio filter, outlier removal).",
    "Samples removed from the dataset, with reason (B:M ratio filter or consensus outlier) and supporting diagnostic values.",
    "Full outlier diagnostics (missingness, PCA Mahalanobis distance, MAD intensity deviation, consensus flag) for every sample that reached the outlier-detection step.",
    "Final sample counts by group, sex, timepoint, and pairing status, for the filtered/normalized dataset.",
    "Final protein counts by completeness (fully complete vs. containing missing values) in the filtered/normalized dataset."
  )
)

normalization_data_workbook <- list(
  README                  = readme,
  Raw_Data_Matrix         = raw_matrix_export,
  Raw_Data_Summary        = raw_data_summary,
  Normalized_Data_Matrix  = normalized_matrix_export,
  Blood_Contamination     = marker_pct_df,
  Protein_Blood_Association = protein_blood_assoc,
  Protein_Filter_Log      = filter_log,
  Filtered_Proteins       = filtered_proteins,
  Sample_Filter_Log       = sample_filter_log,
  Samples_Removed         = sample_removed_reasons,
  Outlier_Diagnostics     = outlier_diag,
  Final_Sample_Summary    = sample_report,
  Final_Protein_Summary   = protein_summary
)

write_xlsx(normalization_data_workbook,
           file.path(config$data_dir, "03_normalization_data_muscle.xlsx"))
cat(" Saved: 03_normalization_data_muscle.xlsx\n")

writeLines(capture.output(sessionInfo()),
           file.path(config$data_dir, "sessionInfo_reports.txt"))

cat("\n>> Reporting complete.\n")
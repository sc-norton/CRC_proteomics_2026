# =============================================================================
# fig_s_variability.R
# Supplementary figure -- per-protein and per-sample variability, muscle and
# plasma (one PDF, one page per tissue, same layout)
#
#   Per protein
#     A  Within-group CV distribution (CTL, CRC, CRC+RET), median marked
#     B  Mean-variance relationship: within-group SD vs mean abundance
#     C  Missing values per protein vs mean abundance
#   Per sample
#     D  Intensity distribution of every sample, grouped
#     E  Sample-sample correlation matrix (Pearson, log2 intensities)
#     F  Proteins quantified per sample
#     G  Each sample's median correlation with the other samples in its group;
#        dashed line = outlier screen (median - 3 MAD across samples)
#
# Data: normalized, NOT imputed (01_normalization/c_data/<tissue>/02_normalized_data_<tissue>.RDS),
# log2 intensities, so missing values are the real ones.
#
# CV: the log-normal (geometric) CV, i.e. the CV on the original intensity
# scale implied by the within-group SD of the log2 values:
#   CV% = 100 * sqrt(exp((ln 2 * SD_log2)^2) - 1)
# This is the standard CV for log-transformed proteomics data. (Fig 2E's CV is SD / mean of the log2 values,
# which is a much smaller number on a different scale.)
#
# Output: 07_figures/fig_s_variability/b_figures/fig_s_variability.pdf (+ PNG per tissue)
#         07_figures/fig_s_variability/c_data/fig_s_variability_data.xlsx
#
# Uses the shared publication layer in 00_theme.R (built at print size).
# =============================================================================

setwd(rprojroot::find_rstudio_root_file())
if (!requireNamespace("pacman", quietly = TRUE)) install.packages("pacman")
pacman::p_load(dplyr, tidyr, tibble, stringr, purrr, ggplot2, ggnewscale, patchwork, cowplot, writexl)

source("07_figures/a_scripts/00_theme.R")   # colors, theme_fig(), fig_with_title(), fig_save()

# --- 0: Configuration ----------------------------------------------------------
config <- list(
  norm = c(Muscle = "01_normalization/c_data/muscle/02_normalized_data_muscle.RDS",
           Plasma = "01_normalization/c_data/plasma/02_normalized_data_plasma.RDS"),
  fig_dir  = "08_supplements/supp_variability/b_figures",
  data_dir = "08_supplements/supp_variability/c_data"
)
dir.create(config$fig_dir,  recursive = TRUE, showWarnings = FALSE)
dir.create(config$data_dir, recursive = TRUE, showWarnings = FALSE)

GROUPS <- c(CTL_T1 = "CTL", CRC_T1 = "CRC", CRC_T2 = "CRC+RET")
GROUP_COLS <- c(CTL = colors$green, CRC = colors$blue, `CRC+RET` = colors$red)   # as in Fig 2E
MIN_N_CV  <- 3      # proteins need >= this many values in a group for a CV / SD
OUTLIER_K <- 3      # panel G screen: median - K * MAD
PAGE_W    <- FIG_PUB$width

# --- 1: Data prep ----------------------------------------------------------------
geo_cv <- function(sd_log2) 100 * sqrt(exp((log(2) * sd_log2)^2) - 1)

prep_tissue <- function(tissue) {
  dal  <- readRDS(config$norm[[tissue]])
  meta <- dal$metadata %>%
    transmute(sample_id, pid, timepoint, group = factor(GROUPS[cancer_time], levels = GROUPS)) %>%
    filter(!is.na(group)) %>%
    arrange(group, pid, timepoint) %>%
    mutate(sample_id = factor(sample_id, levels = sample_id))
  mat  <- as.matrix(dal$data)[, as.character(meta$sample_id)]
  mode(mat) <- "numeric"
  genes <- dal$annotation$gene[match(rownames(mat), dal$annotation$uniprot_id)]

  long <- as_tibble(mat, rownames = "uniprot") %>%
    pivot_longer(-uniprot, names_to = "sample_id", values_to = "log2_int") %>%
    left_join(mutate(meta, sample_id = as.character(sample_id)), by = "sample_id") %>%
    mutate(sample_id = factor(sample_id, levels = levels(meta$sample_id)))

  # per protein x group
  per_protein_group <- long %>%
    filter(!is.na(log2_int)) %>%
    group_by(uniprot, group) %>%
    summarise(n = n(), mean_log2 = mean(log2_int), sd_log2 = sd(log2_int), .groups = "drop") %>%
    filter(n >= MIN_N_CV) %>%
    mutate(cv_pct = geo_cv(sd_log2))

  # per protein overall
  per_protein <- long %>%
    group_by(uniprot) %>%
    summarise(mean_log2 = mean(log2_int, na.rm = TRUE), n_missing = sum(is.na(log2_int)),
              n_samples = n(), .groups = "drop") %>%
    mutate(pct_missing = 100 * n_missing / n_samples,
           gene = genes[match(uniprot, rownames(mat))])

  # per sample
  cmat <- cor(mat, use = "pairwise.complete.obs")
  grp  <- setNames(as.character(meta$group), as.character(meta$sample_id))
  med_r_within <- vapply(colnames(cmat), function(s) {
    same <- setdiff(names(grp)[grp == grp[[s]]], s)
    median(cmat[s, same], na.rm = TRUE)
  }, numeric(1))
  per_sample <- meta %>%
    mutate(n_quantified = colSums(!is.na(mat))[as.character(sample_id)],
           median_log2  = apply(mat, 2, median, na.rm = TRUE)[as.character(sample_id)],
           iqr_log2     = apply(mat, 2, IQR, na.rm = TRUE)[as.character(sample_id)],
           median_r_within_group = med_r_within[as.character(sample_id)])
  thr <- median(per_sample$median_r_within_group) - OUTLIER_K * mad(per_sample$median_r_within_group)
  per_sample <- per_sample %>% mutate(flag = median_r_within_group < thr)

  cor_long <- as_tibble(cmat, rownames = "s1") %>%
    pivot_longer(-s1, names_to = "s2", values_to = "r") %>%
    mutate(s1 = factor(s1, levels = levels(meta$sample_id)),
           s2 = factor(s2, levels = rev(levels(meta$sample_id))))

  cv_summary <- per_protein_group %>%
    group_by(group) %>%
    summarise(n_proteins = n(), median_cv = median(cv_pct), q25 = quantile(cv_pct, 0.25),
              q75 = quantile(cv_pct, 0.75), median_sd_log2 = median(sd_log2), .groups = "drop")

  list(tissue = tissue, meta = meta, long = long, per_protein_group = per_protein_group,
       per_protein = per_protein, per_sample = per_sample, outlier_threshold = thr,
       cor_long = cor_long, cv_summary = cv_summary, n_proteins = nrow(mat))
}

tissues <- map(set_names(names(config$norm)), prep_tissue)

# --- 2: Panel builders -------------------------------------------------------------
group_colour_scale <- function(aes = "colour", ...) {
  if (aes == "colour") scale_colour_manual(values = GROUP_COLS, name = NULL, ...)
  else scale_fill_manual(values = GROUP_COLS, name = NULL, ...)
}
theme_small_legend <- function() {
  theme(legend.position = "top", legend.justification = "left",
        legend.text = element_text(size = FIG_PUB$small_size, margin = margin(r = 6)),
        legend.box.margin = margin(0, 0, -6, 0), legend.key.size = unit(7, "pt"))
}

panel_A <- function(d) {
  df  <- d$per_protein_group
  lim <- quantile(df$cv_pct, 0.99)
  med <- d$cv_summary %>% mutate(label = sprintf("%s %.1f%%", group, median_cv))
  ggplot(df, aes(cv_pct, colour = group)) +
    geom_density(linewidth = 0.5, adjust = 0.8) +
    geom_vline(data = med, aes(xintercept = median_cv, colour = group), linetype = "22",
               linewidth = 0.35, show.legend = FALSE) +
    annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.3,
             label = paste(c("Median CV:", med$label), collapse = "\n"),
             size = fig_pt(FIG_PUB$small_size), lineheight = 0.95) +
    group_colour_scale() +
    scale_x_continuous(limits = c(0, lim), expand = c(0, 0)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
    labs(x = "Within-group CV (%)", y = "Density") +
    theme_fig() + theme_small_legend()
}

panel_B <- function(d) {
  ggplot(d$per_protein_group, aes(mean_log2, sd_log2, colour = group)) +
    geom_point(size = 0.25, alpha = 0.25) +
    geom_smooth(method = "loess", formula = y ~ x, se = FALSE, linewidth = 0.6, span = 0.5) +
    group_colour_scale(guide = "none") +
    scale_y_continuous(limits = c(0, quantile(d$per_protein_group$sd_log2, 0.995)),
                       expand = expansion(mult = c(0, 0.03))) +
    labs(x = expression("Mean "*log[2]*" intensity"), y = expression("Within-group SD ("*log[2]*")")) +
    theme_fig()
}

panel_C <- function(d) {
  df <- d$per_protein
  n_complete <- sum(df$n_missing == 0)
  ggplot(df, aes(mean_log2, pct_missing)) +
    geom_point(size = 0.35, alpha = 0.35, colour = "grey30") +
    geom_smooth(method = "loess", formula = y ~ x, se = FALSE, colour = "black", linewidth = 0.5,
                span = 0.6) +
    annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.3,
             label = sprintf("%s of %s proteins\nwith no missing values",
                             format(n_complete, big.mark = ","), format(nrow(df), big.mark = ",")),
             size = fig_pt(FIG_PUB$small_size), lineheight = 0.95) +
    scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0.02, 0.02))) +
    labs(x = expression("Mean "*log[2]*" intensity"), y = "Samples missing (%)") +
    theme_fig()
}

panel_D <- function(d) {
  ggplot(d$long %>% filter(!is.na(log2_int)), aes(sample_id, log2_int, fill = group)) +
    geom_boxplot(outlier.size = 0.15, outlier.alpha = 0.4, linewidth = 0.2, width = 0.75,
                 outlier.colour = "grey40") +
    group_colour_scale("fill") +
    labs(x = NULL, y = expression(log[2]*" intensity")) +
    theme_fig() + theme_small_legend() +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 5))
}

panel_E <- function(d) {
  ggplot(d$per_sample, aes(sample_id, n_quantified, fill = group)) +
    geom_col(width = 0.75) +
    geom_hline(yintercept = d$n_proteins, linetype = "22", linewidth = 0.3, colour = "grey30") +
    group_colour_scale("fill", guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(0, 0.05)), limits = c(0, d$n_proteins)) +
    labs(x = NULL, y = "Proteins quantified") +
    theme_fig() +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
}

panel_F <- function(d) {
  lv  <- levels(d$meta$sample_id)
  ann <- d$meta %>% mutate(x = as.integer(sample_id))
  n   <- length(lv)
  rng <- range(d$cor_long$r[d$cor_long$s1 != d$cor_long$s2], na.rm = TRUE)
  ggplot(d$cor_long, aes(x = as.integer(s1), y = n + 1 - as.integer(factor(s2, levels = lv)))) +
    geom_tile(aes(fill = r)) +
    scale_fill_gradient(low = "white", high = colors$blue_dark, limits = rng,
                        oob = scales::squish, name = "Pearson r",
                        guide = guide_colourbar(barheight = unit(0.9, "in"), barwidth = unit(6, "pt"))) +
    ggnewscale::new_scale_fill() +
    # group bars along the top and left
    geom_tile(data = ann, aes(x = x, y = n + 1.6, fill = group), height = 0.9, inherit.aes = FALSE) +
    geom_tile(data = ann, aes(x = -0.6, y = n + 1 - x, fill = group), width = 0.9, inherit.aes = FALSE) +
    group_colour_scale("fill", guide = "none") +
    coord_equal(expand = FALSE, clip = "off") +
    scale_x_continuous(breaks = NULL) + scale_y_continuous(breaks = NULL) +
    labs(x = NULL, y = NULL) +
    theme_fig() +
    theme(axis.line = element_blank(), legend.position = "right",
          legend.text = element_text(size = FIG_PUB$small_size))
}

panel_G <- function(d) {
  ggplot(d$per_sample, aes(sample_id, median_r_within_group, fill = group)) +
    geom_point(shape = 21, size = 1.4, stroke = 0.25, colour = "black") +
    geom_hline(yintercept = d$outlier_threshold, linetype = "22", linewidth = 0.35, colour = colors$red) +
    geom_text(data = filter(d$per_sample, flag), aes(label = sample_id), vjust = -0.8,
              size = fig_pt(5), fontface = "bold") +
    group_colour_scale("fill", guide = "none") +
    labs(x = NULL, y = "Median r within group") +
    theme_fig() +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 5))
}

# --- 3: Page assembly ----------------------------------------------------------------
build_page <- function(d) {
  W <- PAGE_W
  n_s <- nrow(d$meta)
  n_g <- table(d$meta$group)
  h1 <- 2.15; h2 <- 2.05; h3 <- 3.0
  w1 <- W / 3

  row1 <- plot_grid(
    fig_with_title(panel_A(d), "A", "Protein CV", "Within-group, geometric CV", w1, h1),
    fig_with_title(panel_B(d), "B", "Mean\u2013variance", "Within-group SD vs abundance", w1, h1),
    fig_with_title(panel_C(d), "C", "Missing values", "Per protein vs abundance", w1, h1),
    nrow = 1)
  row2 <- fig_with_title(panel_D(d), "D", "Sample intensity distributions",
                         sprintf("%d samples (%s); normalized log2 intensities, not imputed", n_s,
                                 paste(sprintf("%s %d", names(n_g), n_g), collapse = ", ")),
                         W, h2)
  wF <- 3.3; wR <- W - wF
  right <- plot_grid(
    fig_with_title(panel_E(d), "F", "Proteins quantified", "Per sample; dashed = all proteins", wR, h3 * 0.45),
    fig_with_title(panel_G(d), "G", "Sample agreement",
                   sprintf("Median correlation with own group; dashed = median \u2212 %d MAD", OUTLIER_K),
                   wR, h3 * 0.55),
    ncol = 1, rel_heights = c(0.45, 0.55))
  row3 <- plot_grid(
    fig_with_title(panel_F(d), "E", "Sample\u2013sample correlation", "Ordered by group, then participant",
                   wF, h3, left_in = 0.25),
    right, nrow = 1, rel_widths = c(wF, wR))

  header <- ggdraw() + draw_label(d$tissue, x = 0.005, hjust = 0, size = FIG_PUB$title_size + 2,
                                  fontface = "bold", colour = "black")
  h_head <- 0.3
  list(plot = plot_grid(header, row1, row2, row3, ncol = 1, rel_heights = c(h_head, h1, h2, h3)),
       h = h_head + h1 + h2 + h3)
}

pages <- map(tissues, build_page)
page_h <- max(map_dbl(pages, "h"))
pdf_path <- file.path(config$fig_dir, "fig_s_variability.pdf")
grDevices::cairo_pdf(pdf_path, width = PAGE_W, height = page_h, onefile = TRUE)
walk(pages, ~ print(.x$plot))
grDevices::dev.off()
iwalk(pages, ~ fig_save(.x$plot, file.path(config$fig_dir, paste0("fig_s_variability_", tolower(.y))),
                        PAGE_W, page_h))

# --- 4: Companion workbook ------------------------------------------------------------
bind_t <- function(what) imap_dfr(tissues, ~ .x[[what]] %>% mutate(tissue = .y, .before = 1) %>%
                                     mutate(across(where(is.factor), as.character)))
write_xlsx(list(
  README = tibble(Note = c(
    "Normalized, non-imputed log2 intensities (01_normalization/c_data/<tissue>/02_normalized_data_<tissue>.RDS). Groups: CTL (CTL_T1), CRC (CRC_T1), CRC+RET (CRC_T2).",
    sprintf("CV_by_group / Protein_group_stats: per protein x group with >= %d values; cv_pct = geometric CV = 100 * sqrt(exp((ln 2 * sd_log2)^2) - 1).", MIN_N_CV),
    "Protein_missingness: per protein mean log2 intensity and number / % of samples missing.",
    sprintf("Sample_stats: proteins quantified, median and IQR of log2 intensity, median Pearson r with the other samples in the same group; flag = below median - %d MAD of that statistic (tissue-wise).", OUTLIER_K),
    "Sample_correlations: full pairwise Pearson correlation matrix (pairwise-complete), long format.",
    paste("Generated by fig_s_variability.R on", Sys.Date()))),
  CV_by_group          = bind_t("cv_summary"),
  Protein_group_stats  = bind_t("per_protein_group"),
  Protein_missingness  = bind_t("per_protein"),
  Sample_stats         = bind_t("per_sample"),
  Sample_correlations  = bind_t("cor_long") %>% filter(as.character(s1) != as.character(s2))
), file.path(config$data_dir, "fig_s_variability_data.xlsx"))

message("Done. Variability figure written to ", pdf_path)

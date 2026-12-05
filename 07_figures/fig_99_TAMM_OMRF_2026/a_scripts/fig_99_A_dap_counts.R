# =============================================================================
# fig_99_A_dap_counts.R
# TAMM / OMRF 2026 conference slides -- compact remake of fig_02 panel A
# (DAPs per contrast, p-value / FDR / Pi-value).
#
# Changes vs. 07_figures/fig_02_summary/a_scripts/fig_02_FINAL.R (panel A):
#   * "Total Quantified" bar removed -- it forced a 0-2000 y-axis that
#     flattened every DAP bar (esp. plasma). The universe size now lives in
#     each tissue's subtitle ("1,958 proteins quantified").
#   * Tissues built per-tissue (own y-axis each) and placed side by side
#     -> landscape footprint for slides instead of the 6 x 8 in portrait.
#   * One shared horizontal legend along the bottom; plot title off by default
#     (the slide title does that job). Toggle with config$show_title.
#   * Contrast labels wrapped to two lines so they fit narrow panels.
#   * config$layout_ncol = 1 stacks the tissues instead, for a tall/narrow
#     slot on a slide (adjust fig_w / fig_h to match).
#   * config$show_robust = TRUE (saved as fig_99_A_dap_counts_robust): muscle
#     bars show all DAPs faded with the BLOOD-ROBUST subset solid on top,
#     labelled "robust (total)". Robust = significant in both the unadjusted
#     and blood_pct-adjusted limma models, same direction, and a low-blood
#     protein for the CTL contrasts (|blood_pct_r_within| < 0.3), from
#     99_sensitivity_analysis/a_scripts/02_blood_robust_contrasts_muscle.R.
#     Plasma is unchanged (the blood confound is a biopsy issue).
# =============================================================================

# --- 0: Setup ----------------------------------------------------------------
# dplyr::first/desc/select/count are namespaced on purpose: Bioconductor
# packages loaded in the same session (S4Vectors, IRanges, AnnotationDbi --
# e.g. after running the WGCNA scripts) mask the dplyr versions.
setwd(rprojroot::find_rstudio_root_file())
if (!requireNamespace("pacman", quietly = TRUE)) install.packages("pacman")
pacman::p_load(readxl, dplyr, tidyr, tibble, stringr, purrr, ggplot2,
               patchwork, scales, openxlsx)

# --- Configuration -----------------------------------------------------------
config <- list(
  limma_muscle = "03_analysis/c_data/muscle/limma/limma_results_all_muscle_cv.xlsx",
  limma_plasma = "03_analysis/c_data/plasma/limma/limma_results_all_plasma.xlsx",
  robust_rds   = "99_sensitivity_analysis/c_data/blood_robust_contrasts/blood_robust_contrasts_muscle.rds",
  show_robust  = TRUE,   # TRUE = overlay blood-robust muscle DAPs (saved with "_robust")
  robust_alpha = 0.35,    # alpha of the faded "all DAPs" bar behind the robust subset
  # robust version is one legend row taller: fig_h_robust replaces fig_h
  fig_h_robust = 3.7,
  theme_file   = "07_figures/a_scripts/00_theme.R",
  fig_dir      = "07_figures/fig_99_TAMM_OMRF_2026/b_figures",
  data_dir     = "07_figures/fig_99_TAMM_OMRF_2026/c_data",
  out_stem     = "fig_99_A_dap_counts",
  # Layout / sizing (inches). Side-by-side default; for stacked use
  # layout_ncol = 1, fig_w = 3.6, fig_h = 5.6.
  layout_ncol  = 2,
  fig_w        = 7,
  fig_h        = 3.4,
  base_size    = 11,
  label_size   = 3.4,   # geom_text size (mm) for bar counts
  show_title   = FALSE
)
dir.create(config$fig_dir,  showWarnings = FALSE, recursive = TRUE)
dir.create(config$data_dir, showWarnings = FALSE, recursive = TRUE)

source(config$theme_file)

# --- Shared constants --------------------------------------------------------
thresh    <- 0.05
pi_thresh <- 0.05

CONTRASTS <- c("Cancer", "Residual", "Training")

comp_labels <- c(
  Cancer   = "CRC\nvs CTL",
  Residual = "CRC+RET\nvs CTL",
  Training = "CRC+RET\nvs CRC"
)

METHOD_LABELS <- c("p < 0.05", "FDR < 0.05", "Π < 0.05")
METHOD_COLORS <- setNames(c(colors$blue_light, colors$blue, colors$blue_dark),
                          METHOD_LABELS)

tissue_colors <- c(Muscle = colors$pink_dark, Plasma = colors$aqua_dark)
BG_COLORS     <- c(Muscle = alpha(colors$pink, 0.2),
                   Plasma = alpha(colors$aqua, 0.2))

# --- 1: Load data ------------------------------------------------------------
limma_results <- list(
  Muscle = setNames(lapply(CONTRASTS, \(s) read_excel(config$limma_muscle, sheet = s)), CONTRASTS),
  Plasma = setNames(lapply(CONTRASTS, \(s) read_excel(config$limma_plasma, sheet = s)), CONTRASTS)
)

# --- 2: Data prep ------------------------------------------------------------
prep_dap_counts <- function(tissue) {
  res <- limma_results[[tissue]]
  imap_dfr(res, \(df, comp) tibble(
    comparison = comp,
    `p-value`  = sum(df$P.Value   < thresh,    na.rm = TRUE),
    FDR        = sum(df$adj.P.Val < thresh,    na.rm = TRUE),
    `Pi-value` = sum(df$Pi.Val    < pi_thresh, na.rm = TRUE)
  )) |>
    pivot_longer(-comparison, names_to = "method", values_to = "n") |>
    mutate(
      tissue     = tissue,
      method     = factor(method, levels = c("p-value", "FDR", "Pi-value"),
                          labels = METHOD_LABELS),
      comparison = factor(comparison, levels = CONTRASTS),
      n_quant    = nrow(res$Cancer)  # same universe across contrasts
    )
}

dap_counts <- map(c(Muscle = "Muscle", Plasma = "Plasma"), prep_dap_counts)

# Blood-robust muscle counts (same three criteria). Robust calls require
# significance in BOTH models, so they are a subset of the totals above.
ROBUST_TISSUES <- character(0)
if (config$show_robust) {
  if (!file.exists(config$robust_rds)) {
    stop("Robust results not found at ", config$robust_rds,
         " -- run 99_sensitivity_analysis/a_scripts/02_blood_robust_contrasts_muscle.R first.")
  }
  crit_map <- c("P.Value < 0.05" = "p-value", "adj.P.Val < 0.05" = "FDR", "Pi.Val < 0.05" = "Pi-value")
  robust_counts <- readRDS(config$robust_rds)$call_counts |>
    dplyr::mutate(method = unname(crit_map[criterion]), n_robust = robust_up + robust_down) |>
    filter(!is.na(method)) |>
    transmute(comparison = factor(contrast, levels = CONTRASTS),
              method = factor(method, levels = c("p-value", "FDR", "Pi-value"), labels = METHOD_LABELS),
              n_robust)
  if (nrow(robust_counts) != length(CONTRASTS) * length(METHOD_LABELS)) {
    stop("call_counts in ", config$robust_rds, " must cover P.Value, adj.P.Val and Pi.Val for every contrast",
         " -- re-run 02_blood_robust_contrasts_muscle.R with summary_criteria = c('P.Value', 'Pi.Val', 'adj.P.Val').")
  }
  dap_counts$Muscle <- dap_counts$Muscle |> left_join(robust_counts, by = c("comparison", "method"))
  bad <- dap_counts$Muscle |> filter(n_robust > n)
  if (nrow(bad) > 0) stop("Robust count exceeds total -- robust run used a different limma file than ", config$limma_muscle)
  ROBUST_TISSUES <- "Muscle"
}
PART_ALPHA <- c("Blood-robust" = 1, "Not robust" = config$robust_alpha)

# --- 3: Plot builder ---------------------------------------------------------
dodge <- position_dodge(width = 0.8)

build_dap_plot <- function(df, tissue, show_y_title = TRUE) {
  y_max  <- max(df$n)
  robust <- tissue %in% ROBUST_TISSUES
  p <- ggplot(df, aes(x = comparison, y = n, fill = method)) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf,
             fill = BG_COLORS[[tissue]])
  if (robust) {
    p <- p +
      geom_col(aes(alpha = "Not robust"), position = dodge, width = 0.75) +
      geom_col(aes(y = n_robust, alpha = "Blood-robust"), position = dodge, width = 0.75) +
      geom_text(aes(label = n_robust, y = n + y_max * 0.11),
                position = dodge, vjust = 0,
                size = config$label_size, fontface = "bold") +
      geom_text(aes(label = paste0("(", n, ")"), y = n + y_max * 0.025),
                position = dodge, vjust = 0,
                size = config$label_size * 0.8, colour = colors$gray_dark) +
      scale_alpha_manual(values = PART_ALPHA, breaks = names(PART_ALPHA), name = NULL,
                         guide = guide_legend(order = 2,
                                              override.aes = list(fill = colors$gray_dark)))
  } else {
    p <- p +
      geom_col(position = dodge, width = 0.75) +
      geom_text(aes(label = n, y = n + y_max * 0.025),
                position = dodge, vjust = 0,
                size = config$label_size, fontface = "bold")
  }
  p +
    scale_fill_manual(values = METHOD_COLORS, drop = FALSE,
                      # with the robust overlay the panels' fill keys differ and
                      # would not merge, so only the robust panel draws the legend
                      guide = if (length(ROBUST_TISSUES) > 0 && !robust) "none" else
                        guide_legend(order = 1, override.aes = list(alpha = 1))) +
    scale_x_discrete(labels = comp_labels) +
    scale_y_continuous(expand = expansion(mult = c(0, if (robust) 0.24 else 0.15)),
                       breaks = breaks_pretty(n = 4)) +
    labs(
      x        = NULL,
      y        = if (show_y_title) "DAPs (n)" else NULL,
      title    = tissue,
      subtitle = paste0(comma(unique(df$n_quant)), " proteins quantified",
                        if (robust) "; label = robust (all)" else ""),
      fill     = NULL
    ) +
    theme_cr(base_size = config$base_size, title_hjust = 0) +
    theme(
      plot.title    = element_text(colour = tissue_colors[[tissue]],
                                   size = config$base_size + 2,
                                   margin = margin(b = 1)),
      plot.subtitle = element_text(colour = colors$gray_dark, face = "plain",
                                   size = config$base_size - 1,
                                   margin = margin(b = 4)),
      axis.text     = element_text(colour = "black"),
      axis.text.x   = element_text(lineheight = 0.9, colour = "black"),
      axis.ticks.x  = element_blank(),
      plot.margin   = margin(4, 6, 2, 4)
    )
}

stacked <- config$layout_ncol == 1
plots <- imap(dap_counts, \(df, tissue)
              build_dap_plot(df, tissue,
                             show_y_title = stacked || tissue == "Muscle"))

fig_a <- wrap_plots(plots, ncol = config$layout_ncol) +
  plot_layout(guides = "collect") +
  plot_annotation(title = if (config$show_title) "DAPs per Contrast" else NULL) &
  theme(
    legend.position   = "bottom",
    legend.direction  = "horizontal",
    legend.box        = "vertical",
    legend.spacing.y  = unit(1, "pt"),
    legend.margin     = margin(0, 0, 0, 0),
    legend.box.margin = margin(-6, 0, 0, 0),
    legend.key.size   = unit(0.9, "lines"),
    legend.text       = element_text(size = config$base_size, face = "bold")
  )

# --- 4: Save -----------------------------------------------------------------
out_stem <- paste0(config$out_stem, if (config$show_robust) "_robust" else "")
out <- file.path(config$fig_dir, out_stem)
fig_h <- if (config$show_robust) config$fig_h_robust else config$fig_h
ggsave(paste0(out, ".pdf"), fig_a, width = config$fig_w, height = fig_h,
       device = cairo_pdf)
ggsave(paste0(out, ".png"), fig_a, width = config$fig_w, height = fig_h,
       dpi = 300, bg = "white")

# --- 5: Excel export ---------------------------------------------------------
wb <- createWorkbook()
iwalk(dap_counts, \(df, tissue) {
  sheet_df <- df |>
    mutate(method = as.character(method)) |>
    pivot_wider(names_from = method, values_from = any_of(c("n", "n_robust"))) |>
    mutate(comparison = as.character(comparison),
           comparison_label = str_replace_all(comp_labels[comparison], "\n", " ")) |>
    relocate(comparison_label, .after = comparison)
  addWorksheet(wb, tissue)
  writeData(wb, tissue, sheet_df)
})
addWorksheet(wb, "README")
writeData(wb, "README", tibble(Note = c(
  "Counts of proteins significant at 0.05 per contrast and method (p-value, BH FDR, Pi-value).",
  "n_quant = total proteins quantified in that tissue (limma universe).",
  if (config$show_robust) "n_robust (Muscle) = blood-robust DAPs: significant in both the unadjusted and blood_pct limma models, same direction, low-blood protein for Cancer/Residual (02_blood_robust_contrasts_muscle.R)." else NULL,
  "Cancer = CRC vs CTL; Residual = CRC+RET vs CTL; Training = CRC+RET vs CRC.",
  paste("Generated by fig_99_A_dap_counts.R on", Sys.Date())
)))
saveWorkbook(wb, file.path(config$data_dir, paste0(out_stem, ".xlsx")),
             overwrite = TRUE)

# =============================================================================
# fig_99_B_pathway_direction.R
# TAMM / OMRF 2026 conference slides -- remake of fig_02 panel B
# (significant GSEA pathways per contrast).
#
# Changes vs. 07_figures/fig_02_summary/a_scripts/fig_02_FINAL.R (panel B):
#   * Bars now show DIRECTION (up = NES > 0, down = NES < 0) as a diverging
#     chart, summed across the 7 databases. The per-database split (7
#     dodged bars x 3 contrasts) is unreadable at slide size and hides the
#     main pattern; it is still exported per tissue in the companion xlsx.
#   * Same counting rule as fig_02 GSEA_COUNT_MODE = "representative":
#     significant (BH FDR < 0.05) in this contrast AND a survivor of the
#     pooled redundancy filter (representative_lookup).
#   * Per-tissue plots with their own (symmetric) y-axis, side by side --
#     same footprint, contrast order and labels as fig_99_A so the two
#     panels line up on a slide. config$layout_ncol = 1 stacks them.
#   * config$show_robust = TRUE (saved as fig_99_B_pathway_direction_robust):
#     muscle bars show all significant pathways faded with the BLOOD-ROBUST
#     subset solid on top, labelled "robust (total)". Robust = GSEA FDR < 0.05
#     with the same NES sign when proteins are ranked by the unadjusted AND
#     the blood_pct-adjusted limma t (02_blood_robust_contrasts_muscle.R).
#     The robust run has no GO Slim, so GO Slim is dropped from the muscle
#     counts in this version (config$robust_drop_db). Plasma is unchanged.
# =============================================================================

# --- 0: Setup ----------------------------------------------------------------
# dplyr::first/desc/select/count are namespaced on purpose: Bioconductor
# packages loaded in the same session (S4Vectors, IRanges, AnnotationDbi --
# e.g. after running the WGCNA scripts) mask the dplyr versions.
setwd(rprojroot::find_rstudio_root_file())
if (!requireNamespace("pacman", quietly = TRUE)) install.packages("pacman")
pacman::p_load(dplyr, tidyr, tibble, stringr, purrr, ggplot2,
               patchwork, scales, openxlsx)

# --- Configuration -----------------------------------------------------------
config <- list(
  gsea_data    = "03_analysis/c_data/gsea_consolidated/gsea_pathway_data_consolidated.rds",
  robust_rds   = "99_sensitivity_analysis/c_data/blood_robust_contrasts/blood_robust_contrasts_muscle.rds",
  show_robust  = TRUE,      # TRUE = overlay blood-robust muscle pathways (saved with "_robust")
  robust_alpha = 0.35,       # alpha of the faded "all pathways" bar behind the robust subset
  robust_drop_db = "GO Slim",# not in the robust GSEA run -> cannot be called robust
  fig_h_robust = 3.7,        # one legend row taller
  theme_file   = "07_figures/a_scripts/00_theme.R",
  fig_dir      = "07_figures/fig_99_TAMM_OMRF_2026/b_figures",
  data_dir     = "07_figures/fig_99_TAMM_OMRF_2026/c_data",
  out_stem     = "fig_99_B_pathway_direction",
  gsea_group   = "SURV",
  # Layout / sizing (inches) -- matches fig_99_A. Stacked: layout_ncol = 1,
  # fig_w = 3.6, fig_h = 5.6.
  layout_ncol  = 2,
  fig_w        = 7,
  fig_h        = 3.4,
  base_size    = 11,
  label_size   = 3.4,
  show_title   = FALSE
)
dir.create(config$fig_dir,  showWarnings = FALSE, recursive = TRUE)
dir.create(config$data_dir, showWarnings = FALSE, recursive = TRUE)

source(config$theme_file)

# --- Shared constants --------------------------------------------------------
CONTRASTS <- c("Cancer", "Residual", "Training")
TISSUES   <- c("Muscle", "Plasma")

comp_labels <- c(
  Cancer   = "CRC\nvs CTL",
  Residual = "CRC+RET\nvs CTL",
  Training = "CRC+RET\nvs CRC"
)

DIR_LEVELS <- c("Up", "Down")
DIR_LABELS <- c(Up = "Up (NES > 0)", Down = "Down (NES < 0)")
DIR_COLORS <- c(Up = colors$red, Down = colors$blue)

tissue_colors <- c(Muscle = colors$pink_dark, Plasma = colors$aqua_dark)
BG_COLORS     <- c(Muscle = alpha(colors$pink, 0.2),
                   Plasma = alpha(colors$aqua, 0.2))

# --- 1: Load data ------------------------------------------------------------
if (!file.exists(config$gsea_data)) {
  stop("Consolidated GSEA data not found at ", config$gsea_data,
       " -- run 02_gsea_pathway_consolidation.R first.")
}
gsea_pathway_data <- readRDS(config$gsea_data)

sig_pathways <- gsea_pathway_data$gsea_supp_full |>
  filter(group == config$gsea_group, comparison %in% CONTRASTS, significant) |>
  mutate(tissue = as.character(tissue), database = as.character(database)) |>
  semi_join(gsea_pathway_data$representative_lookup |>
              filter(group == config$gsea_group),
            by = c("tissue", "database", "ID")) |>
  mutate(direction = if_else(NES > 0, "Up", "Down"))

# --- 2: Data prep ------------------------------------------------------------
prep_direction_counts <- function(tissue_i) {
  sig_pathways |>
    filter(tissue == tissue_i) |>
    dplyr::count(comparison, direction) |>
    complete(comparison = CONTRASTS, direction = DIR_LEVELS,
             fill = list(n = 0L)) |>
    mutate(
      tissue     = tissue_i,
      comparison = factor(comparison, levels = CONTRASTS),
      direction  = factor(direction,  levels = DIR_LEVELS),
      n_signed   = if_else(direction == "Up", n, -n)
    )
}

ROBUST_TISSUES <- character(0)
if (config$show_robust) {
  if (!file.exists(config$robust_rds)) {
    stop("Robust results not found at ", config$robust_rds,
         " -- run 99_sensitivity_analysis/a_scripts/02_blood_robust_contrasts_muscle.R first.")
  }
  concord <- readRDS(config$robust_rds)$concordance
  if (is.null(concord)) stop("No GSEA concordance in ", config$robust_rds, " (was run_gsea = FALSE?)")
  robust_ids <- concord |>
    filter(pathway_call == "robust") |>
    transmute(comparison = contrast, database, ID,
              direction = if_else(robust_dir == "up", "Up", "Down"), robust = TRUE)
  sig_pathways <- sig_pathways |>
    filter(!(tissue == "Muscle" & database %in% config$robust_drop_db)) |>
    left_join(robust_ids, by = c("comparison", "database", "ID", "direction")) |>
    dplyr::mutate(robust = tissue == "Muscle" & coalesce(robust, FALSE))
  ROBUST_TISSUES <- "Muscle"
}

dir_counts <- map(setNames(TISSUES, TISSUES), prep_direction_counts)
if (config$show_robust) {
  rob_n <- sig_pathways |>
    filter(tissue == "Muscle", robust) |>
    dplyr::count(comparison, direction, name = "n_robust")
  dir_counts$Muscle <- dir_counts$Muscle |>
    left_join(rob_n |> dplyr::mutate(comparison = factor(comparison, levels = CONTRASTS),
                                     direction  = factor(direction,  levels = DIR_LEVELS)),
              by = c("comparison", "direction")) |>
    dplyr::mutate(n_robust = coalesce(n_robust, 0L),
                  n_robust_signed = if_else(direction == "Up", n_robust, -n_robust))
}
PART_ALPHA <- c("Blood-robust" = 1, "Not robust" = config$robust_alpha)

# --- 3: Plot builder ---------------------------------------------------------
build_direction_plot <- function(df, tissue, show_y_title = TRUE) {
  robust <- tissue %in% ROBUST_TISSUES
  y_lim  <- max(df$n, 1)
  pad    <- y_lim * 0.04
  # Unique pathways across contrasts (a pathway significant in 2 contrasts
  # counts once here, but appears in both bars).
  n_tot  <- sig_pathways |> filter(tissue == !!tissue) |>
    distinct(database, ID) |> nrow()
  lab_df <- df |>
    mutate(y_lab = if_else(direction == "Up", n + pad, -n - pad),
           vjust = if_else(direction == "Up", 0, 1))

  p <- ggplot(df, aes(x = comparison, y = n_signed, fill = direction)) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf,
             fill = BG_COLORS[[tissue]])
  if (robust) {
    # "robust (total)": robust count bold, total grey, side by side over the bar
    lab_df <- lab_df |> dplyr::mutate(x_num = as.numeric(comparison))
    p <- p +
      geom_col(aes(alpha = "Not robust"), width = 0.6) +
      geom_col(aes(y = n_robust_signed, alpha = "Blood-robust"), width = 0.6) +
      geom_hline(yintercept = 0, linewidth = 0.4) +
      geom_text(data = lab_df, aes(x = x_num - 0.02, y = y_lab, label = n_robust, vjust = vjust),
                hjust = 1, size = config$label_size, fontface = "bold") +
      geom_text(data = lab_df, aes(x = x_num + 0.02, y = y_lab, label = paste0("(", n, ")"), vjust = vjust),
                hjust = 0, size = config$label_size * 0.8, colour = colors$gray_dark) +
      scale_alpha_manual(values = PART_ALPHA, breaks = names(PART_ALPHA), name = NULL,
                         guide = guide_legend(order = 2,
                                              override.aes = list(fill = colors$gray_dark)))
  } else {
    p <- p +
      geom_col(width = 0.6) +
      geom_hline(yintercept = 0, linewidth = 0.4) +
      geom_text(data = lab_df,
                aes(y = y_lab, label = n, vjust = vjust),
                size = config$label_size, fontface = "bold")
  }
  p +
    scale_fill_manual(values = DIR_COLORS, labels = DIR_LABELS, drop = FALSE,
                      # with the robust overlay the panels' fill keys differ and
                      # would not merge, so only the robust panel draws the legend
                      guide = if (length(ROBUST_TISSUES) > 0 && !robust) "none" else
                        guide_legend(order = 1, override.aes = list(alpha = 1))) +
    scale_x_discrete(labels = comp_labels) +
    scale_y_continuous(limits = c(-y_lim, y_lim) * 1.22,
                       breaks = breaks_pretty(n = 5),
                       labels = \(x) abs(x)) +
    labs(
      x        = NULL,
      y        = if (show_y_title) "Pathways (n)" else NULL,
      title    = tissue,
      subtitle = if (robust) paste0(n_tot, " pathways; label = robust (all)")
                 else paste0(n_tot, " unique pathways, FDR < 0.05"),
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
plots <- imap(dir_counts, \(df, tissue)
              build_direction_plot(df, tissue,
                                   show_y_title = stacked || tissue == "Muscle"))

fig_b <- wrap_plots(plots, ncol = config$layout_ncol) +
  plot_layout(guides = "collect") +
  plot_annotation(title = if (config$show_title) "Pathway Enrichment" else NULL) &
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
out   <- file.path(config$fig_dir, out_stem)
fig_h <- if (config$show_robust) config$fig_h_robust else config$fig_h
ggsave(paste0(out, ".pdf"), fig_b, width = config$fig_w, height = fig_h,
       device = cairo_pdf)
ggsave(paste0(out, ".png"), fig_b, width = config$fig_w, height = fig_h,
       dpi = 300, bg = "white")

# --- 5: Excel export ---------------------------------------------------------
# Per tissue: direction counts (what's plotted) plus the database x direction
# breakdown (what fig_02 panel B showed), and the pathway-level list.
wb <- createWorkbook()
iwalk(dir_counts, \(df, tissue) {
  by_db <- sig_pathways |>
    filter(tissue == !!tissue) |>
    dplyr::count(comparison, database, direction) |>
    complete(comparison = CONTRASTS,
             database   = unname(gsea_pathway_data$params$db_slots),
             direction  = DIR_LEVELS, fill = list(n = 0L)) |>
    pivot_wider(names_from = direction, values_from = n) |>
    mutate(Total = Up + Down) |>
    arrange(factor(comparison, levels = CONTRASTS),
            factor(database, levels = unname(gsea_pathway_data$params$db_slots)))

  summary_df <- df |>
    dplyr::select(comparison, direction, n) |>
    pivot_wider(names_from = direction, values_from = n) |>
    mutate(Total = Up + Down) |>
    left_join(if ("n_robust" %in% names(df))
                df |> dplyr::select(comparison, direction, n_robust) |>
                  pivot_wider(names_from = direction, values_from = n_robust,
                              names_prefix = "robust_") |>
                  mutate(robust_Total = robust_Up + robust_Down)
              else tibble(comparison = factor(CONTRASTS, levels = CONTRASTS)),
              by = "comparison") |>
    mutate(comparison_label = str_replace_all(comp_labels[as.character(comparison)], "\n", " "),
           comparison = as.character(comparison)) |>
    relocate(comparison_label, .after = comparison)

  sh <- paste0(tissue, "_counts")
  addWorksheet(wb, sh)
  writeData(wb, sh, summary_df)
  writeData(wb, sh, by_db, startRow = nrow(summary_df) + 4)

  sh2 <- paste0(tissue, "_pathways")
  addWorksheet(wb, sh2)
  writeData(wb, sh2, sig_pathways |>
              filter(tissue == !!tissue) |>
              arrange(factor(comparison, levels = CONTRASTS), database, dplyr::desc(NES)) |>
              dplyr::select(comparison, database, direction, ID, Description_clean,
                     NES, pvalue, p.adjust, setSize, any_of("robust")))
})
addWorksheet(wb, "README")
writeData(wb, "README", tibble(Note = c(
  "Significant GSEA pathways (BH FDR < 0.05) per contrast, split by NES sign.",
  "Only pathways surviving the pooled redundancy filter (representative_lookup) are counted -- same rule as fig_02 panel B 'representative' mode.",
  "*_counts: top table = plotted totals; lower table = database x direction breakdown.",
  "*_pathways: pathway-level list behind the counts.",
  if (config$show_robust) paste0("robust (Muscle) = GSEA FDR < 0.05, same NES sign, ranked by both the unadjusted and blood_pct limma t (02_blood_robust_contrasts_muscle.R). ",
                                 paste(config$robust_drop_db, collapse = ", "), " dropped from muscle counts (not in the robust run).") else NULL,
  "Cancer = CRC vs CTL; Residual = CRC+RET vs CTL; Training = CRC+RET vs CRC.",
  paste("Generated by fig_99_B_pathway_direction.R on", Sys.Date())
)))
saveWorkbook(wb, file.path(config$data_dir, paste0(out_stem, ".xlsx")),
             overwrite = TRUE)

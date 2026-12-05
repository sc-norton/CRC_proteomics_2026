# =============================================================================
# fig_99_F_protein_counts.R
# TAMM / OMRF 2026 conference slides -- 1 x 1 in icon of total proteins
# analysed per tissue (muscle, plasma), in the tissue colours used in
# fig_99_A/B (Muscle = colors$pink_dark, Plasma = colors$aqua_dark).
#
# Count = rows in each tissue's limma results (the quantified universe; same
# definition as the "proteins quantified" subtitle in fig_99_A).
# No axes: counts (black) printed above the bars, tissue names below.
# =============================================================================

# --- 0: Setup ----------------------------------------------------------------
setwd(rprojroot::find_rstudio_root_file())
if (!requireNamespace("pacman", quietly = TRUE)) install.packages("pacman")
pacman::p_load(readxl, dplyr, tibble, ggplot2, scales)

# --- Configuration -----------------------------------------------------------
config <- list(
  limma_muscle = "03_analysis/c_data/muscle/limma/limma_results_all_muscle_cv.xlsx",
  limma_plasma = "03_analysis/c_data/plasma/limma/limma_results_all_plasma.xlsx",
  theme_file   = "07_figures/a_scripts/00_theme.R",
  fig_dir      = "07_figures/fig_99_TAMM_OMRF_2026/b_figures",
  out_stem     = "fig_99_F_protein_counts",
  fig_w        = 1,     # inches
  fig_h        = 1,
  count_size   = 2.6,   # mm (~7.4 pt) -- numbers above bars
  base_size    = 7      # pt -- tissue names
)
dir.create(config$fig_dir, showWarnings = FALSE, recursive = TRUE)

source(config$theme_file)
tissue_colors <- c(Muscle = colors$pink_dark, Plasma = colors$aqua_dark)

# --- 1: Data -----------------------------------------------------------------
counts <- tibble(
  tissue = factor(c("Muscle", "Plasma"), levels = c("Muscle", "Plasma")),
  n      = c(nrow(read_excel(config$limma_muscle, sheet = "Cancer")),
             nrow(read_excel(config$limma_plasma, sheet = "Cancer")))
)

# --- 2: Plot -----------------------------------------------------------------
p <- ggplot(counts, aes(x = tissue, y = n, fill = tissue)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = comma(n)), colour = "black", vjust = -0.35,
            size = config$count_size, fontface = "bold") +
  scale_fill_manual(values = tissue_colors, guide = "none") +
  scale_y_continuous(limits = c(0, max(counts$n) * 1.22), expand = c(0, 0)) +
  labs(x = NULL, y = NULL) +
  theme_void(base_size = config$base_size) +
  theme(
    axis.text.x = element_text(face = "bold", colour = "black",
                               size = config$base_size, margin = margin(t = 1.5)),
    axis.line.x = element_line(colour = "black", linewidth = 0.3),
    plot.margin = margin(2, 2, 2, 2)
  )

# --- 3: Save -----------------------------------------------------------------
out <- file.path(config$fig_dir, config$out_stem)
ggsave(paste0(out, ".pdf"), p, width = config$fig_w, height = config$fig_h,
       device = cairo_pdf)
ggsave(paste0(out, ".png"), p, width = config$fig_w, height = config$fig_h,
       dpi = 600, bg = "transparent")

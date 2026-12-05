# =============================================================================
# fig_99_C_pathway_reversal.R
# TAMM / OMRF 2026 conference slides -- slide version of fig_05 panel B
# (pathway NES reversal scatter, muscle).
# Pathway sets (config$db_sets): GO Slim + Hallmark (as in fig_05) and
# GO:BP only. Each set x each size variant is saved separately.
#
# Data/selection logic mirrors build_panel_B() in
# 07_figures/fig_05_reversal/a_scripts/fig_05_panel_B_pathway.R:
#   CRC vs CTL NES (x) against CRC+RET vs CRC NES (y); pathways significant
#   (BH FDR < 0.05) in either contrast; redundancy-filter survivors only.
# Pathway short names are read from pathway_label_map in that script, so
# label edits there carry over here.
#
# Changes for the slide:
#   * Sized for the right-hand side of a 16:9 slide, next to fig_99_A over
#     fig_99_B (7 x 3.4 in each -> 6.8 in tall). Default 5.6 x 6.8 in.
#   * Also saves a small, label-free version (_small, 3.4 x 4.1 in) for a
#     tight slot -- see config$variants.
#   * Outputs: fig_99_C_pathway_reversal[_gobp][_small].pdf/.png
#   * Real NES axes (titles + tick values) instead of in-panel callouts.
#   * Fixed point size (set-size legend dropped), one compact legend block.
#   * Lighter quadrant shading so red/blue points don't vanish into it.
#   * Corner quadrant labels kept clear of points/labels (labels repelled
#     inside an inner box).
# =============================================================================

# --- 0: Setup ----------------------------------------------------------------
# dplyr::first/desc/select/count are namespaced on purpose: Bioconductor
# packages loaded in the same session (S4Vectors, IRanges, AnnotationDbi --
# e.g. after running the WGCNA scripts) mask the dplyr versions.
setwd(rprojroot::find_rstudio_root_file())
if (!requireNamespace("pacman", quietly = TRUE)) install.packages("pacman")
pacman::p_load(dplyr, tidyr, tibble, purrr, ggplot2, ggrepel, scales, openxlsx)

# --- Configuration -----------------------------------------------------------
config <- list(
  gsea_data    = "03_analysis/c_data/gsea_consolidated/gsea_pathway_data_consolidated.rds",
  theme_file   = "07_figures/a_scripts/00_theme.R",
  label_script = "07_figures/fig_05_reversal/a_scripts/fig_05_panel_B_pathway.R",
  fig_dir      = "07_figures/fig_99_TAMM_OMRF_2026/b_figures",
  data_dir     = "07_figures/fig_99_TAMM_OMRF_2026/c_data",
  out_stem     = "fig_99_C_pathway_reversal",
  gsea_group   = "SURV",
  tissue       = "Muscle",
  # Which pathway set(s) to build -- names from db_sets below.
  #   "gobp" only                    -> GO:BP plots only
  #   "slim_hallmark" only           -> GO Slim + Hallmark only (as fig_05)
  #   c("slim_hallmark", "gobp")     -> both
  run_sets     = c("slim_hallmark", "gobp"),
  # Pathway sets -- each saved as <out_stem><set suffix><variant suffix>.
  # seed = ggrepel label-placement seed; try another value if labels collide.
  db_sets = list(
    slim_hallmark = list(suffix = "",      dbs = c("GO Slim", "Hallmark"),
                         name = "GO Slim + Hallmark", sheet = "SlimHallmark",
                         seed = 42),
    gobp          = list(suffix = "_gobp", dbs = "GO:BP",
                         name = "GO:BP",              sheet = "GOBP",
                         seed = 1)
  ),
  x_comp       = "Cancer",     # CRC vs CTL
  y_comp       = "Training",   # CRC+RET vs CRC
  padj_thresh  = 0.05,
  show_title   = FALSE,
  # Output variants -- every entry is saved as <out_stem><suffix>.pdf/.png.
  # Sizes in inches; text sizes in pt (base_size) or mm (label/quad_size).
  variants = list(
    labelled = list(suffix = "",          show_labels = TRUE,
                    fig_w = 5.6, fig_h = 6.8, base_size = 11,
                    label_size = 3.0, quad_size = 3.4, point_size = 3.2,
                    lim_pad = 1.25, legend_stack = FALSE),
    small    = list(suffix = "_small",    show_labels = FALSE,
                    fig_w = 3.4, fig_h = 4.1, base_size = 9,
                    label_size = NA,  quad_size = 2.4, point_size = 2.6,
                    lim_pad = 1.35, legend_stack = TRUE)
  )
)
dir.create(config$fig_dir,  showWarnings = FALSE, recursive = TRUE)
dir.create(config$data_dir, showWarnings = FALSE, recursive = TRUE)

source(config$theme_file)

# Pull ONLY the pathway_label_map assignment out of the fig_05 panel B script
# (sourcing the whole file would also run its pacman call and define
# build_panel_B(), which depends on fig_05_style.R).
local({
  exprs <- parse(config$label_script)
  is_map <- vapply(exprs, \(e) is.call(e) && identical(e[[1]], as.name("<-")) &&
                     identical(e[[2]], as.name("pathway_label_map")), logical(1))
  if (!any(is_map)) stop("pathway_label_map not found in ", config$label_script)
  eval(exprs[[which(is_map)[1]]], envir = globalenv())
})

# --- Shared constants --------------------------------------------------------
SIG_LEVELS <- c("Both", "CRC v CTL only", "CRC+RET v CRC only")
SIG_COLORS <- c("Both"               = colors$green,
                "CRC v CTL only"     = colors$blue,
                "CRC+RET v CRC only" = colors$red)   # = pal_shared in fig_05_style.R
DB_SHAPES  <- c("GO Slim" = 21, "Hallmark" = 24, "GO:BP" = 21)

# Short names for GO:BP terms (keyed by Description_clean). GO Slim and
# Hallmark names come from pathway_label_map in the fig_05 script (keyed by
# raw Description); anything in neither map falls back to Description_clean.
GOBP_LABELS <- c(
  "Actin cytoskeleton organization"                      = "Actin Cytoskeleton Org.",
  "Cytokinesis"                                          = "Cytokinesis",
  "Proton transmembrane transport"                       = "Proton Transport",
  "Extracellular matrix organization"                    = "ECM Organization",
  "Organelle assembly"                                   = "Organelle Assembly",
  "Positive regulation of cellular component biogenesis" = "+ Reg. Component Biogenesis",
  "Cell motility"                                        = "Cell Motility",
  "Cell adhesion"                                        = "Cell Adhesion",
  "Muscle structure development"                         = "Muscle Structure Dev.",
  "Dna biosynthetic process"                             = "DNA Biosynthesis",
  "Regulation of neuron apoptotic process"               = "Reg. Neuron Apoptosis",
  "Endoplasmic reticulum organization"                   = "ER Organization",
  "Proteasomal protein catabolic process"                = "Proteasomal Catabolism",
  "Small molecule biosynthetic process"                  = "Small Molecule Biosynthesis",
  "Metabolic compound salvage"                           = "Metabolite Salvage",
  "Modified amino acid metabolic process"                = "Modified AA Metabolism",
  "Protein modification by small protein removal"        = "Small Protein Removal",
  "Nucleoside monophosphate biosynthetic process"        = "NMP Biosynthesis"
)

QUADS <- tibble(
  q     = c("TL", "TR", "BR", "BL"),
  title = c("Reversed", "Exacerbated", "Reversed", "Exacerbated"),
  x     = c(-Inf,  Inf,  Inf, -Inf),
  y     = c( Inf,  Inf, -Inf, -Inf),
  hjust = c(0, 1, 1, 0),
  vjust = c(1, 1, 0, 0),
  fill  = c(colors$blue_dark, colors$red_dark, colors$blue_dark, colors$red_dark)
)

# --- 1: Load data ------------------------------------------------------------
if (!file.exists(config$gsea_data)) {
  stop("Consolidated GSEA data not found at ", config$gsea_data,
       " -- run 02_gsea_pathway_consolidation.R first.")
}
gsea_pathway_data <- readRDS(config$gsea_data)

# --- 2: Data prep ------------------------------------------------------------
prep_reversal_data <- function(gpd, dbs) {
  base <- gpd$gsea_supp_full |>
    filter(group == config$gsea_group, tissue == config$tissue,
           database %in% dbs) |>
    mutate(database = as.character(database))

  pick <- function(comp, suffix) {
    base |>
      filter(comparison == comp) |>
      dplyr::select(ID, Description, Description_clean, database, setSize, NES, p.adjust) |>
      rename_with(\(x) paste0(x, "_", suffix), c(NES, p.adjust, setSize))
  }

  rep_lookup <- gpd$representative_lookup |>
    filter(group == config$gsea_group, tissue == config$tissue,
           database %in% dbs) |>
    mutate(database = as.character(database))

  full_join(pick(config$x_comp, "x"), pick(config$y_comp, "y"),
            by = c("ID", "Description", "Description_clean", "database")) |>
    filter(p.adjust_x < config$padj_thresh | p.adjust_y < config$padj_thresh) |>
    semi_join(rep_lookup, by = c("database", "ID")) |>
    mutate(
      sig_in = case_when(
        p.adjust_x < config$padj_thresh & p.adjust_y < config$padj_thresh ~ "Both",
        p.adjust_x < config$padj_thresh ~ "CRC v CTL only",
        TRUE                            ~ "CRC+RET v CRC only"
      ),
      sig_in   = factor(sig_in, levels = SIG_LEVELS),
      q        = case_when(
        NES_x <  0 & NES_y >= 0 ~ "TL", NES_x >= 0 & NES_y >= 0 ~ "TR",
        NES_x >= 0 & NES_y <  0 ~ "BR", TRUE                    ~ "BL"
      ),
      reversed = q %in% c("TL", "BR"),
      label    = coalesce(unname(pathway_label_map[Description]),
                          unname(GOBP_LABELS[Description_clean]),
                          Description_clean)
    )
}

# One entry per pathway set: plotted data, quadrant counts, Spearman test
bad_sets <- setdiff(config$run_sets, names(config$db_sets))
if (length(bad_sets) > 0) stop("config$run_sets not in db_sets: ", paste(bad_sets, collapse = ", "))

reversal_sets <- map(config$db_sets[config$run_sets], \(ds) {
  nes_df <- prep_reversal_data(gsea_pathway_data, ds$dbs)
  list(
    ds      = ds,
    nes_df  = nes_df,
    nes_rho = suppressWarnings(cor.test(nes_df$NES_x, nes_df$NES_y,
                                        method = "spearman", exact = FALSE)),
    quad_df = QUADS |>
      left_join(dplyr::count(nes_df, q), by = "q") |>
      mutate(n     = coalesce(n, 0L),
             label = sprintf("%s\nn = %d (%.0f%%)", title, n, 100 * n / nrow(nes_df)))
  )
})

# --- 3: Plot builder ---------------------------------------------------------
build_reversal_plot <- function(df, quad_df, rho, v, set_name, seed = 42) {
  # Axis half-width: max |NES| + headroom (v$lim_pad, rounded to 0.25) so
  # corner tags don't sit on the outermost points.
  lim   <- ceiling(max(abs(c(df$NES_x, df$NES_y)), na.rm = TRUE) * v$lim_pad * 4) / 4
  inner <- lim * 0.97

  # Invisible repulsion points ("" labels are never drawn but still repel)
  # tiled over the four corner-tag boxes, so labels can use the whole panel
  # except the corners. Box size as a fraction of the axis span -- bump
  # these if you lengthen the quadrant tags.
  span   <- 2 * lim
  corner <- tidyr::expand_grid(
    sx = c(-1, 1), sy = c(-1, 1),
    fx = seq(0, 0.19, by = 0.03), fy = seq(0, 0.11, by = 0.03)
  ) |>
    transmute(NES_x = sx * (lim - fx * span), NES_y = sy * (lim - fy * span),
              label = "", sig_in = factor(NA, levels = SIG_LEVELS))
  lab_df <- bind_rows(df |> dplyr::select(NES_x, NES_y, label, sig_in), corner)

  label_layer <- geom_label_repel(
    data = lab_df,
    aes(label = label, fill = sig_in),
    colour = "white", size = v$label_size, fontface = "bold",
    label.size = NA, label.padding = unit(0.14, "lines"),
    box.padding = 0.5, point.padding = 0.3, min.segment.length = 0,
    point.size = v$point_size + 2.5,  # keep labels off the points
    segment.colour = "grey40", segment.size = 0.3,
    force = 5, force_pull = 0.5, max.iter = 2e5, max.time = 10,
    max.overlaps = Inf, seed = seed, show.legend = FALSE,
    xlim = c(-inner, inner), ylim = c(-inner, inner)
    )

  sub <- sprintf("Muscle | %s | %d pathways\n%d reversed (%.0f%%) | \u03c1 = %.2f, p = %.2f",
                 set_name, nrow(df), sum(df$reversed), 100 * mean(df$reversed),
                 rho$estimate, rho$p.value)

  ggplot(df, aes(x = NES_x, y = NES_y)) +
    annotate("rect", xmin = 0, xmax = Inf,  ymin = 0,    ymax = Inf, fill = colors$red,  alpha = 0.10) +
    annotate("rect", xmin = -Inf, xmax = 0, ymin = -Inf, ymax = 0,   fill = colors$red,  alpha = 0.10) +
    annotate("rect", xmin = 0, xmax = Inf,  ymin = -Inf, ymax = 0,   fill = colors$blue, alpha = 0.10) +
    annotate("rect", xmin = -Inf, xmax = 0, ymin = 0,    ymax = Inf, fill = colors$blue, alpha = 0.10) +
    geom_hline(yintercept = 0, linewidth = 0.4, colour = "grey50", linetype = "dashed") +
    geom_vline(xintercept = 0, linewidth = 0.4, colour = "grey50", linetype = "dashed") +
    geom_point(aes(fill = sig_in, shape = database),
               size = v$point_size, colour = "white", stroke = 0.5) +
    (if (v$show_labels) label_layer else NULL) +
    geom_label(
      data = quad_df,
      aes(x = x, y = y, label = label, hjust = hjust, vjust = vjust),
      fill = quad_df$fill, colour = "white", alpha = 0.85,
      size = v$quad_size, fontface = "bold", lineheight = 1.0,
      label.size = NA, label.padding = unit(0.25, "lines"),
      inherit.aes = FALSE
    ) +
    scale_fill_manual(values = SIG_COLORS, drop = FALSE,
                      name = "Significant in:") +
    scale_shape_manual(values = DB_SHAPES, name = NULL) +
    scale_x_continuous(breaks = breaks_pretty(n = 5)) +
    scale_y_continuous(breaks = breaks_pretty(n = 5)) +
    coord_cartesian(xlim = c(-lim, lim), ylim = c(-lim, lim), expand = FALSE) +
    guides(
      # legend_stack: one item per row, title on top, the two legends side
      # by side -- fits narrow figures
      fill  = guide_legend(order = 1, ncol = if (v$legend_stack) 1 else NULL,
                           nrow = if (v$legend_stack) NULL else 1,
                           title.position = if (v$legend_stack) "top" else "left",
                           override.aes = list(shape = 21, size = v$point_size + 0.8, colour = "white")),
      # shape key only when the set mixes databases
      shape = if (n_distinct(df$database) < 2) "none" else guide_legend(order = 2, ncol = if (v$legend_stack) 1 else NULL,
                           nrow = if (v$legend_stack) NULL else 1,
                           title.position = "top",
                           override.aes = list(size = v$point_size + 0.3, fill = "grey40", colour = "white"))
    ) +
    labs(
      x        = "NES: CRC vs CTL",
      y        = "NES: CRC+RET vs CRC",
      title    = if (config$show_title) "Pathway Reversal" else NULL,
      subtitle = sub
    ) +
    theme_cr(base_size = v$base_size, title_hjust = 0) +
    theme(
      aspect.ratio      = 1,
      axis.text         = element_text(colour = "black"),
      plot.subtitle     = element_text(colour = colors$gray_dark, face = "plain",
                                       size = v$base_size - 1,
                                       margin = margin(b = 4)),
      legend.position   = "bottom",
      legend.box        = if (v$legend_stack) "horizontal" else "vertical",
      legend.box.just   = "top",
      legend.spacing.y  = unit(0, "pt"),
      legend.margin     = margin(0, 0, 0, 0),
      legend.box.margin = margin(-4, 0, 0, 0),
      legend.title      = element_text(size = v$base_size - 1, face = "bold"),
      legend.text       = element_text(size = v$base_size - 1, face = "bold"),
      plot.margin       = margin(4, 8, 2, 4)
    )
}

# --- 4: Build + save (every pathway set x every size variant) ---------------
walk(reversal_sets, \(rs) {
  walk(config$variants, \(v) {
    p   <- build_reversal_plot(rs$nes_df, rs$quad_df, rs$nes_rho, v,
                               rs$ds$name, rs$ds$seed)
    out <- file.path(config$fig_dir, paste0(config$out_stem, rs$ds$suffix, v$suffix))
    ggsave(paste0(out, ".pdf"), p, width = v$fig_w, height = v$fig_h,
           device = cairo_pdf)
    ggsave(paste0(out, ".png"), p, width = v$fig_w, height = v$fig_h,
           dpi = 300, bg = "white")
  })
})

# --- 5: Excel export ---------------------------------------------------------
# One workbook; per pathway set a <sheet>_pathways and <sheet>_quadrants tab.
wb <- createWorkbook()
walk(reversal_sets, \(rs) {
  sh <- paste0(rs$ds$sheet, "_pathways")
  addWorksheet(wb, sh)
  writeData(wb, sh, rs$nes_df |>
              arrange(q, dplyr::desc(abs(NES_x) + abs(NES_y))) |>
              transmute(quadrant = q, reversed, sig_in = as.character(sig_in),
                        database, ID, label, Description = Description_clean,
                        NES_CRCvCTL = NES_x, padj_CRCvCTL = p.adjust_x,
                        NES_CRCRETvCRC = NES_y, padj_CRCRETvCRC = p.adjust_y,
                        setSize = coalesce(setSize_x, setSize_y)))
  sh <- paste0(rs$ds$sheet, "_quadrants")
  addWorksheet(wb, sh)
  writeData(wb, sh, rs$quad_df |> dplyr::select(q, title, n))
})
addWorksheet(wb, "README")
writeData(wb, "README", tibble(Note = c(
  "Muscle GSEA NES: CRC vs CTL (x) vs CRC+RET vs CRC (y).",
  "Pathway sets: SlimHallmark = GO Slim + Hallmark (as fig_05 panel B); GOBP = GO:BP only.",
  "Pathways significant (BH FDR < 0.05) in either contrast; redundancy-filter survivors only (same rule as fig_05 panel B).",
  "Quadrants: TL/BR = reversed by training; TR/BL = exacerbated.",
  map_chr(reversal_sets, \(rs) sprintf("%s: n = %d, Spearman rho = %.3f, p = %.3g",
                                        rs$ds$name, nrow(rs$nes_df),
                                        rs$nes_rho$estimate, rs$nes_rho$p.value)),
  paste("Generated by fig_99_C_pathway_reversal.R on", Sys.Date())
)))
saveWorkbook(wb, file.path(config$data_dir, paste0(config$out_stem, ".xlsx")),
             overwrite = TRUE)

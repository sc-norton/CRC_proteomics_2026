# =============================================================================
# fig_99_H_robust_reversal.R
# TAMM / OMRF 2026 conference slides -- pathway reversal scatter (as
# fig_99_C) restricted to BLOOD-ROBUST CRC vs CTL pathways.
#
# Points = pathways whose CRC vs CTL GSEA result is "robust" in
# 99_sensitivity_analysis/a_scripts/02_blood_robust_contrasts_muscle.R:
# p.adjust < 0.05 with the same NES sign under BOTH the blood_pct-adjusted
# and the unadjusted limma ranking. Optionally (include_training_only) also
# pathways robust in CRC+RET vs CRC only.
#   x = NES, CRC vs CTL      } from the blood_pct-adjusted ranking -- identical
#   y = NES, CRC+RET vs CRC  } to the original GSEA (checked: r = 1.000)
#   fill = robust significance (both contrasts / CRC vs CTL only / ...)
#   shape = source (GO [BP/CC/MF], Hallmark, Reactome, KEGG; no GO Slim --
#           the robust run doesn't build it)
# use_redundancy_filter keeps only pathways in the consolidated GSEA's
# representative_lookup (same filter as fig_99_C / fig_04), removing
# near-duplicate GO terms.
#
# Read with the shared-group caveat: CRC vs CTL and CRC+RET vs CRC share the
# CRC_T1 samples with opposite signs, which pushes points TOWARD the
# "Reversed" quadrants by chance. Points in the "Exacerbated" quadrants are
# therefore conservative (they occur despite that pull).
# Outputs: fig_99_H_robust_reversal[_small].pdf/.png + xlsx.
# =============================================================================

# --- 0: Setup ----------------------------------------------------------------
# dplyr::select/count/desc are namespaced on purpose: Bioconductor packages
# loaded in the same session (S4Vectors, IRanges, AnnotationDbi) mask them.
setwd(rprojroot::find_rstudio_root_file())
if (!requireNamespace("pacman", quietly = TRUE)) install.packages("pacman")
pacman::p_load(dplyr, tidyr, tibble, stringr, purrr, ggplot2, ggrepel, scales, openxlsx)

# --- Configuration -----------------------------------------------------------
config <- list(
  robust_rds   = "99_sensitivity_analysis/c_data/blood_robust_contrasts/blood_robust_contrasts_muscle.rds",
  gsea_data    = "03_analysis/c_data/gsea_consolidated/gsea_pathway_data_consolidated.rds",
  theme_file   = "07_figures/a_scripts/00_theme.R",
  label_script = "07_figures/fig_05_reversal/a_scripts/fig_05_panel_B_pathway.R",
  fig_dir      = "07_figures/fig_99_TAMM_OMRF_2026/b_figures",
  data_dir     = "07_figures/fig_99_TAMM_OMRF_2026/c_data",
  out_stem     = "fig_99_H_robust_reversal",
  gsea_group   = "SURV",
  tissue       = "Muscle",
  databases    = c("Hallmark", "GO:BP", "GO:MF", "GO:CC", "KEGG", "Reactome"),
  use_redundancy_filter = TRUE,
  include_training_only = TRUE,   # TRUE adds pathways robust in CRC+RET vs CRC only
  nes_ranking  = "blood_pct",      # "blood_pct" (= original GSEA) or "none"
  wrap_width   = 24,
  label_seed   = 42,
  show_title   = FALSE,
  variants = list(
    labelled = list(suffix = "",       show_labels = TRUE,
                    fig_w = 5.6, fig_h = 6.8, base_size = 11,
                    label_size = 2.7, quad_size = 3.4, point_size = 3.0,
                    lim_pad = 1.25, legend_stack = FALSE),
    small    = list(suffix = "_small", show_labels = FALSE,
                    fig_w = 3.4, fig_h = 4.1, base_size = 9,
                    label_size = NA,  quad_size = 2.4, point_size = 2.6,
                    lim_pad = 1.35, legend_stack = TRUE)
  )
)
dir.create(config$fig_dir,  showWarnings = FALSE, recursive = TRUE)
dir.create(config$data_dir, showWarnings = FALSE, recursive = TRUE)

source(config$theme_file)

# pathway_label_map only (short Hallmark names)
local({
  exprs  <- parse(config$label_script)
  is_map <- vapply(exprs, \(e) is.call(e) && identical(e[[1]], as.name("<-")) &&
                     identical(e[[2]], as.name("pathway_label_map")), logical(1))
  if (!any(is_map)) stop("pathway_label_map not found in ", config$label_script)
  eval(exprs[[which(is_map)[1]]], envir = globalenv())
})

# --- Shared constants --------------------------------------------------------
SIG_LEVELS <- c("Both", "CRC v CTL only", "CRC+RET v CRC only")
SIG_COLORS <- c("Both"               = colors$green,
                "CRC v CTL only"     = colors$blue,
                "CRC+RET v CRC only" = colors$red)
# shape by source (GO BP/CC/MF share one shape; ggplot has only 5 fillable shapes)
DB_SHAPES  <- c("GO" = 21, "Hallmark" = 24, "Reactome" = 22, "KEGG" = 25)
source_of  <- function(db) if_else(str_starts(db, "GO:"), "GO", db)

# Short names for long pathway descriptions (keyed by Description). Hallmark
# names come from pathway_label_map in the fig_05 script.
SHORT_LABELS <- c(
  "Regulation of Insulin-like Growth Factor (IGF) transport and uptake by Insulin-like Growth Factor Binding Proteins (IGFBPs)" = "IGF transport & uptake by IGFBPs",
  "Platelet activation, signaling and aggregation"       = "Platelet activation",
  "Response to elevated platelet cytosolic Ca2+"         = "Platelet Ca2+ response",
  "Metal ion transmembrane transporter activity"         = "Metal ion transporter activity",
  "metal ion transmembrane transporter activity"         = "Metal ion transporter activity",
  "monoatomic cation transmembrane transporter activity" = "Cation transporter activity",
  "inorganic cation transmembrane transporter activity"  = "Inorganic cation transporter activity",
  "Activation of the mRNA upon binding of the cap-binding complex and eIFs, and subsequent binding to 43S" = "mRNA activation for translation",
  "Pathways of neurodegeneration - multiple diseases"    = "Neurodegeneration pathways"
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

fix_label <- function(desc, db) {
  short <- if_else(db == "Hallmark", unname(pathway_label_map[desc]), NA_character_)
  x <- coalesce(short, unname(SHORT_LABELS[desc]), desc)
  x <- paste0(toupper(substr(x, 1, 1)), substring(x, 2))
  x |>
    str_replace_all("\\bmRNA\\b", "mRNA") |>
    str_replace_all("\\bAtp\\b", "ATP") |>
    str_replace_all("\\bDna\\b", "DNA")
}

# --- 1: Load data ------------------------------------------------------------
if (!file.exists(config$robust_rds)) {
  stop("Robust GSEA results not found at ", config$robust_rds,
       " -- run 99_sensitivity_analysis/a_scripts/02_blood_robust_contrasts_muscle.R first.")
}
concord <- readRDS(config$robust_rds)$concordance
if (is.null(concord)) stop("No GSEA concordance in ", config$robust_rds, " (was run_gsea = FALSE?)")

nes_col <- paste0("NES_", config$nes_ranking)
wide <- concord |>
  filter(contrast %in% c("Cancer", "Training"), database %in% config$databases) |>
  transmute(contrast, database, ID, Description, call = pathway_call, NES = .data[[nes_col]]) |>
  pivot_wider(names_from = contrast, values_from = c(call, NES))

if (config$use_redundancy_filter) {
  rep_lookup <- readRDS(config$gsea_data)$representative_lookup |>
    filter(group == config$gsea_group, tissue == config$tissue) |>
    transmute(database = as.character(database), ID) |>
    distinct()
  wide <- wide |> semi_join(rep_lookup, by = c("database", "ID"))
}

# --- 2: Data prep ------------------------------------------------------------
nes_df <- wide |>
  dplyr::mutate(rob_x = call_Cancer == "robust", rob_y = call_Training == "robust") |>
  filter(rob_x | (config$include_training_only & rob_y), !is.na(NES_Cancer), !is.na(NES_Training)) |>
  transmute(
    database, ID, Description,
    NES_x = NES_Cancer, NES_y = NES_Training,
    sig_in = factor(case_when(rob_x & rob_y ~ "Both",
                              rob_x         ~ "CRC v CTL only",
                              TRUE          ~ "CRC+RET v CRC only"), levels = SIG_LEVELS),
    q = case_when(NES_x <  0 & NES_y >= 0 ~ "TL", NES_x >= 0 & NES_y >= 0 ~ "TR",
                  NES_x >= 0 & NES_y <  0 ~ "BR", TRUE                    ~ "BL"),
    reversed = q %in% c("TL", "BR"),
    label    = str_wrap(fix_label(Description, database), config$wrap_width)
  ) |>
  dplyr::mutate(source = factor(source_of(database), levels = names(DB_SHAPES)),
                sig_in = droplevels(sig_in))
if (nrow(nes_df) < 3) stop("Fewer than 3 pathways to plot -- loosen the selection in config.")
message(sprintf("%d pathways plotted (%d reversed)", nrow(nes_df), sum(nes_df$reversed)))

nes_rho <- suppressWarnings(cor.test(nes_df$NES_x, nes_df$NES_y, method = "spearman", exact = FALSE))
quad_df <- QUADS |>
  left_join(dplyr::count(nes_df, q), by = "q") |>
  dplyr::mutate(n = coalesce(n, 0L),
                label = sprintf("%s\nn = %d (%.0f%%)", title, n, 100 * n / nrow(nes_df)))
set_name <- if (config$include_training_only) "blood-robust pathways" else "blood-robust CRC vs CTL pathways"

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

  # narrow (stacked-legend) variant: break the subtitle over three lines
  sub <- sprintf("Muscle | %s%s%d pathways\n%d reversed (%.0f%%) | \u03c1 = %.2f, p = %.2f",
                 set_name, if (v$legend_stack) "\n" else " | ", nrow(df),
                 sum(df$reversed), 100 * mean(df$reversed),
                 rho$estimate, rho$p.value)

  ggplot(df, aes(x = NES_x, y = NES_y)) +
    annotate("rect", xmin = 0, xmax = Inf,  ymin = 0,    ymax = Inf, fill = colors$red,  alpha = 0.10) +
    annotate("rect", xmin = -Inf, xmax = 0, ymin = -Inf, ymax = 0,   fill = colors$red,  alpha = 0.10) +
    annotate("rect", xmin = 0, xmax = Inf,  ymin = -Inf, ymax = 0,   fill = colors$blue, alpha = 0.10) +
    annotate("rect", xmin = -Inf, xmax = 0, ymin = 0,    ymax = Inf, fill = colors$blue, alpha = 0.10) +
    geom_hline(yintercept = 0, linewidth = 0.4, colour = "grey50", linetype = "dashed") +
    geom_vline(xintercept = 0, linewidth = 0.4, colour = "grey50", linetype = "dashed") +
    geom_point(aes(fill = sig_in, shape = source),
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
    scale_fill_manual(values = SIG_COLORS[levels(df$sig_in)], drop = TRUE,
                      name = "Significant (robust) in:") +
    scale_shape_manual(values = DB_SHAPES, name = NULL, drop = TRUE) +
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
      shape = if (n_distinct(df$source) < 2) "none" else guide_legend(order = 2, ncol = if (v$legend_stack) 1 else NULL,
                           nrow = if (v$legend_stack) NULL else 1,
                           title.position = "top",
                           override.aes = list(size = v$point_size + 0.3, fill = "grey40", colour = "white"))
    ) +
    labs(
      x        = "NES: CRC vs CTL",
      y        = "NES: CRC+RET vs CRC",
      title    = if (config$show_title) "Pathway Reversal (blood-robust)" else NULL,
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

# --- 4: Build + save ---------------------------------------------------------
walk(config$variants, \(v) {
  p   <- build_reversal_plot(nes_df, quad_df, nes_rho, v, set_name, config$label_seed)
  out <- file.path(config$fig_dir, paste0(config$out_stem, v$suffix))
  ggsave(paste0(out, ".pdf"), p, width = v$fig_w, height = v$fig_h, device = cairo_pdf)
  ggsave(paste0(out, ".png"), p, width = v$fig_w, height = v$fig_h, dpi = 300, bg = "white")
})

# --- 5: Excel export ---------------------------------------------------------
wb <- createWorkbook()
addWorksheet(wb, "Muscle_pathways")
writeData(wb, "Muscle_pathways", nes_df |>
            arrange(q, dplyr::desc(abs(NES_x) + abs(NES_y))) |>
            transmute(quadrant = q, reversed, robust_in = as.character(sig_in),
                      database = as.character(database), ID, Description,
                      label = str_replace_all(label, "\n", " "),
                      NES_CRCvCTL = NES_x, NES_CRCRETvCRC = NES_y) |>
            left_join(concord |> filter(contrast == "Cancer") |>
                        dplyr::select(database, ID, padj_CRCvCTL_blood = p.adjust_blood_pct,
                                      padj_CRCvCTL_none = p.adjust_none),
                      by = c("database", "ID")) |>
            left_join(concord |> filter(contrast == "Training") |>
                        dplyr::select(database, ID, padj_CRCRETvCRC_blood = p.adjust_blood_pct,
                                      padj_CRCRETvCRC_none = p.adjust_none),
                      by = c("database", "ID")))
addWorksheet(wb, "README")
writeData(wb, "README", tibble(Note = c(
  "Pathways robust in CRC vs CTL: GSEA p.adjust < 0.05, same NES sign, under both blood_pct-adjusted and unadjusted limma rankings (02_blood_robust_contrasts_muscle.R).",
  sprintf("NES shown from the '%s' ranking. Redundancy filter (representative_lookup): %s.",
          config$nes_ranking, config$use_redundancy_filter),
  "Shared-group caveat: CRC vs CTL and CRC+RET vs CRC share CRC_T1 with opposite signs, biasing points toward the Reversed quadrants; Exacerbated placements are conservative.",
  sprintf("Spearman rho = %.3f, p = %.3g", nes_rho$estimate, nes_rho$p.value),
  paste("Generated by fig_99_H_robust_reversal.R on", Sys.Date())
)))
saveWorkbook(wb, file.path(config$data_dir, paste0(config$out_stem, ".xlsx")), overwrite = TRUE)

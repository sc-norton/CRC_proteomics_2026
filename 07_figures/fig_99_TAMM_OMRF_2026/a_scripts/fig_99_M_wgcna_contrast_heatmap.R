# =============================================================================
# fig_99_M_wgcna_contrast_heatmap.R
# TAMM / OMRF 2026 conference slides -- how each BLOOD-ADJUSTED muscle WGCNA
# module changes in each contrast (CRC vs CTL, CRC+RET vs CTL, CRC+RET vs CRC).
#
#   * modules = blood-adjusted network from
#     99_sensitivity_analysis/a_scripts/01_wgcna_blood_adjusted_muscle.R
#   * cell colour = mixed-model contrast (eigengene ~ group + (1 | pid),
#     Kenward-Roger df -- the script's me_lmm table), expressed in SD units
#     (estimate / SD of that module's eigengene across all samples) so modules
#     are on one scale. config$fill_metric = "t" uses the t-ratio instead.
#   * stars = BH FDR across modules within each contrast (as me_lmm);
#     config$mark_raw_p adds a small dot for raw p < 0.05 that misses FDR
#   * dashed outline = CRC vs CTL direction is opposite before blood
#     adjustment (module_summary$direction_flip). Those cells depend on the
#     adjustment extrapolating across non-overlapping blood ranges (CTL
#     7-26%, CRC 15-70%) -- treat as not interpretable.
#   * rows labelled with each module's top GO:BP term (as fig_99_I/J),
#     ordered by config$order_by
# Outputs: fig_99_M_wgcna_contrast_heatmap.pdf/.png + xlsx.
# =============================================================================

# --- 0: Setup ----------------------------------------------------------------
# dplyr::select/count/desc/first are namespaced on purpose: Bioconductor
# packages loaded in the same session (S4Vectors, IRanges, AnnotationDbi) mask them.
setwd(rprojroot::find_rstudio_root_file())
if (!requireNamespace("pacman", quietly = TRUE)) install.packages("pacman")
pacman::p_load(readxl, dplyr, tidyr, tibble, stringr, purrr, ggplot2, scales, openxlsx)

# --- Configuration -----------------------------------------------------------
config <- list(
  report_rds = "99_sensitivity_analysis/c_data/wgcna_blood_adjusted/report_data_wgcna_blood_adjusted_muscle.rds",
  ora_xlsx   = "99_sensitivity_analysis/b_reports/wgcna_blood_adjusted/module_ora_muscle_bloodadj.xlsx",
  theme_file = "07_figures/a_scripts/00_theme.R",
  fig_dir    = "07_figures/fig_99_TAMM_OMRF_2026/b_figures",
  data_dir   = "07_figures/fig_99_TAMM_OMRF_2026/c_data",
  out_stem   = "fig_99_M_wgcna_contrast_heatmap",
  contrasts  = c(Cancer = "CRC\nvs CTL", Residual = "CRC+RET\nvs CTL", Training = "CRC+RET\nvs CRC"),
  fill_metric = "sd",          # "sd" (estimate / eigengene SD) or "t" (t-ratio)
  fill_cap    = NULL,          # NULL = symmetric max |value|; or e.g. 2
  mark_raw_p  = TRUE,          # small dot for raw p < 0.05 that is not FDR < 0.05
  show_flip   = TRUE,          # dashed outline on cells whose direction flips without blood adjustment
  order_by    = "Cancer",      # contrast to order rows by (highest at top)
  ora_padj    = 0.05,
  wrap_width  = 30,
  short_terms = c(
    "positive regulation of establishment of protein localization to mitochondrion" = "Protein localization to mitochondrion",
    "regulation of establishment of protein localization to mitochondrion"          = "Protein localization to mitochondrion",
    "proteasome-mediated ubiquitin-dependent protein catabolic process"             = "Proteasomal protein catabolism"
  ),
  fig_w            = 4.9,
  fig_h_base       = 1.35,
  fig_h_per_module = 0.32,
  base_size        = 9,
  cell_text_size   = 3.2,
  swatch_size      = 3.2
)
dir.create(config$fig_dir,  showWarnings = FALSE, recursive = TRUE)
dir.create(config$data_dir, showWarnings = FALSE, recursive = TRUE)

source(config$theme_file)

# --- 1: Load -----------------------------------------------------------------
for (f in c(config$report_rds, config$ora_xlsx)) {
  if (!file.exists(f)) stop("Missing ", f, " -- run 99_sensitivity_analysis/a_scripts/01_wgcna_blood_adjusted_muscle.R first.")
}
rd      <- readRDS(config$report_rds)
ora_all <- read_excel(config$ora_xlsx, sheet = "all_modules")
if (is.null(rd$me_lmm)) stop("me_lmm not in ", config$report_rds, " -- re-run the blood-adjusted WGCNA script.")

stale <- setdiff(unique(ora_all$module), rd$module_membership$module)
if (length(stale) > 0) stop("ORA modules not in the current blood-adjusted network: ",
                            paste(stale, collapse = ", "), " -- re-run the WGCNA script.")

# --- 2: Effects --------------------------------------------------------------
me_sd <- rd$me_long |>
  filter(module != "grey") |>
  group_by(module) |>
  summarise(me_sd = stats::sd(eigengene), .groups = "drop")

flips <- if (!is.null(rd$module_summary) && "direction_flip" %in% names(rd$module_summary))
  rd$module_summary |> transmute(module, flip_cancer = direction_flip) else
  tibble(module = character(0), flip_cancer = logical(0))

eff <- rd$me_lmm |>
  filter(named_contrast %in% names(config$contrasts), module != "grey") |>
  left_join(me_sd, by = "module") |>
  left_join(flips, by = "module") |>
  dplyr::mutate(
    value = if (config$fill_metric == "t") t.ratio else estimate / me_sd,
    stars = case_when(fdr < 0.001 ~ "***", fdr < 0.01 ~ "**", fdr < 0.05 ~ "*", TRUE ~ ""),
    raw_only = config$mark_raw_p & p.value < 0.05 & fdr >= 0.05,
    flip = config$show_flip & named_contrast == "Cancer" & coalesce(flip_cancer, FALSE)
  )

# --- 3: Row labels (top GO:BP term) + order ----------------------------------
top_bp <- ora_all |>
  group_by(module) |>
  arrange(p.adjust, pvalue, dplyr::desc(Count), .by_group = TRUE) |>
  slice_head(n = 1) |>
  ungroup() |>
  transmute(module, top_term = Description, top_padj = p.adjust)

row_info <- eff |>
  filter(named_contrast == config$order_by) |>
  dplyr::select(module, sort_val = value) |>
  left_join(top_bp, by = "module") |>
  dplyr::mutate(
    enriched = !is.na(top_padj) & top_padj < config$ora_padj,
    top_disp = coalesce(unname(config$short_terms[top_term]), top_term),
    term     = if_else(enriched,
                       paste0(toupper(substr(top_disp, 1, 1)), substring(top_disp, 2)),
                       paste0("No enriched term (", module, ")")),
    term     = if_else(duplicated(term) | duplicated(term, fromLast = TRUE),
                       paste0(term, " (", module, ")"), term),
    label    = str_wrap(term, config$wrap_width)) |>
  arrange(sort_val)

plot_df <- eff |>
  left_join(row_info |> dplyr::select(module, label), by = "module") |>
  dplyr::mutate(
    label    = factor(label, levels = row_info$label),
    contrast = factor(config$contrasts[named_contrast], levels = config$contrasts),
    cell     = paste0(sprintf("%.2f", value), stars))

cap <- config$fill_cap %||% max(abs(plot_df$value))
plot_df <- plot_df |> dplyr::mutate(fill_val = pmax(pmin(value, cap), -cap),
                                    txt_col  = if_else(abs(fill_val) > 0.6 * cap, "white", "black"))

# --- 4: Plot -----------------------------------------------------------------
fill_name <- if (config$fill_metric == "t") "t" else "Effect\n(SD)"
cap_lines <- c(
  if (config$fill_metric == "t") "Mixed-model t (eigengene ~ group + (1|subject))." else
    "Mixed-model difference in eigengene SD units (eigengene ~ group + (1|subject)).",
  paste0("* FDR < 0.05, ** < 0.01, *** < 0.001 (BH across modules within contrast)",
         if (config$mark_raw_p && any(plot_df$raw_only)) "; dot = p < 0.05 unadjusted" else "", "."),
  if (any(plot_df$flip)) "Dashed outline: direction opposite without blood adjustment (not interpretable)." else NULL
)

swatch_df <- row_info |> dplyr::mutate(label = factor(label, levels = row_info$label))

p <- ggplot(plot_df, aes(x = contrast, y = label)) +
  geom_tile(aes(fill = fill_val), colour = "white", linewidth = 0.6) +
  geom_tile(data = plot_df |> filter(flip), fill = NA, colour = "black",
            linewidth = 0.5, linetype = "22", width = 0.92, height = 0.88) +
  geom_text(aes(label = cell, colour = txt_col), size = config$cell_text_size, fontface = "bold") +
  geom_point(data = plot_df |> filter(raw_only), aes(x = as.numeric(contrast) + 0.36, y = label),
             size = 0.9, colour = "grey25", inherit.aes = FALSE) +
  geom_point(data = swatch_df, aes(x = 0.38, y = label),
             colour = "grey20", fill = swatch_df$module, shape = 22,
             size = config$swatch_size, stroke = 0.25, inherit.aes = FALSE) +
  scale_fill_gradient2(low = colors$blue, mid = "white", high = colors$red,
                       midpoint = 0, limits = c(-cap, cap), breaks = breaks_pretty(n = 3),
                       name = fill_name) +
  scale_colour_identity() +
  scale_x_discrete(position = "top", expand = expansion(add = c(0.35, 0))) +
  coord_cartesian(clip = "off") +
  labs(x = NULL, y = NULL, caption = paste(cap_lines, collapse = "\n")) +
  theme_cr(base_size = config$base_size, title_hjust = 0) +
  theme(
    axis.text       = element_text(colour = "black"),
    axis.text.y     = element_text(lineheight = 0.9, margin = margin(r = 8)),
    axis.text.x.top = element_text(lineheight = 0.9, size = config$base_size - 0.5, face = "bold"),
    axis.ticks      = element_blank(),
    axis.line       = element_blank(),
    panel.grid      = element_blank(),
    legend.position = "right",
    legend.key.height = unit(0.4, "in"),
    legend.key.width  = unit(0.12, "in"),
    legend.title    = element_text(size = config$base_size - 1),
    legend.text     = element_text(size = config$base_size - 1),
    plot.caption    = element_text(size = config$base_size - 2, colour = "grey30", hjust = 0, lineheight = 1),
    plot.caption.position = "plot",
    plot.margin     = margin(4, 4, 2, 2)
  )

fig_h <- config$fig_h_base + config$fig_h_per_module * nrow(row_info)
out <- file.path(config$fig_dir, config$out_stem)
ggsave(paste0(out, ".pdf"), p, width = config$fig_w, height = fig_h, device = cairo_pdf)
ggsave(paste0(out, ".png"), p, width = config$fig_w, height = fig_h, dpi = 300, bg = "white")

# --- 5: Excel export ---------------------------------------------------------
wb <- createWorkbook()
addWorksheet(wb, "module_contrasts")
writeData(wb, "module_contrasts", eff |>
            left_join(row_info |> dplyr::select(module, top_GO_BP = top_term), by = "module") |>
            arrange(factor(named_contrast, levels = names(config$contrasts)), p.value) |>
            transmute(module, top_GO_BP, contrast = named_contrast, estimate, SE, df,
                      lower.CL, upper.CL, t = t.ratio, p = p.value, fdr,
                      eigengene_sd = me_sd, effect_sd = estimate / me_sd,
                      flip_without_blood_adjustment = flip))
addWorksheet(wb, "README")
writeData(wb, "README", tibble(Note = c(
  "Blood-adjusted muscle WGCNA modules (01_wgcna_blood_adjusted_muscle.R), me_lmm table: lmer(eigengene ~ group + (1|pid)), emmeans contrasts, Kenward-Roger df, no multiplicity adjustment; fdr = BH across modules within contrast.",
  "Cancer = CRC vs CTL; Residual = CRC+RET vs CTL; Training = CRC+RET vs CRC (within-subject via the random intercept).",
  "effect_sd = estimate / SD of the module eigengene across all samples.",
  "flip_without_blood_adjustment: CRC vs CTL AUC on the opposite side of 0.5 before adjustment (module_summary$direction_flip); the adjustment extrapolates across non-overlapping blood ranges there.",
  paste("Generated by fig_99_M_wgcna_contrast_heatmap.R on", Sys.Date())
)))
saveWorkbook(wb, file.path(config$data_dir, paste0(config$out_stem, ".xlsx")), overwrite = TRUE)

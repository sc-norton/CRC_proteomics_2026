# =============================================================================
# fig_99_J_wgcna_change_trait_heatmap.R
# TAMM / OMRF 2026 conference slides -- module-trait heatmap on CHANGE scores:
# change in module eigengene (CRC_T2 - CRC_T1) vs change in lean body mass,
# appendicular lean mass and leg extension strength (POST - PRE), CRC survivors.
#
#   * modules = BLOOD-ADJUSTED muscle WGCNA network (same as fig_99_I), from
#     99_sensitivity_analysis/a_scripts/01_wgcna_blood_adjusted_muscle.R
#   * traits  = individual pre/post values exported by fig_01_pheno.R
#     (07_figures/fig_01_pheno/c_data/phenotypic_overview_data.xlsx, Long_Data)
#   * cell    = correlation of delta-ME with delta-trait across survivors who
#     have BOTH muscle samples and both trait values (n shown per column).
#     Spearman by default (config$cor_method): n is ~10, so one large
#     responder can drive a Pearson r.
#   * rows labelled with each module's top GO:BP term, as in fig_99_I;
#     ordered by median delta-ME (most increased with training at the top).
#   * marks: config$sig_on = "p" flags raw p < 0.05 (exploratory) and the
#     caption says so; "fdr" flags BH FDR < 0.05 across all module x trait
#     tests. Both p and FDR are in the xlsx.
#
# Change-score correlations with ~10 people are exploratory: |r| must be
# about 0.63 or larger to reach p < 0.05 at n = 10 (0.71 at n = 8).
# Outputs: fig_99_J_wgcna_change_trait_heatmap.pdf/.png + xlsx.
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
  pheno_xlsx = "07_figures/fig_01_pheno/c_data/phenotypic_overview_data.xlsx",
  theme_file = "07_figures/a_scripts/00_theme.R",
  fig_dir    = "07_figures/fig_99_TAMM_OMRF_2026/b_figures",
  data_dir   = "07_figures/fig_99_TAMM_OMRF_2026/c_data",
  out_stem   = "fig_99_J_wgcna_change_trait_heatmap",
  pre        = "CRC_T1",
  post       = "CRC_T2",
  cor_method = "spearman",     # "spearman" or "pearson"
  sig_on     = "p",            # "p" (raw, exploratory) or "fdr"
  sig_cut    = 0.05,
  ora_padj   = 0.05,
  wrap_width = 30,
  # variable_label in Long_Data -> column label on the slide
  traits = c(
    "Lean Body Mass (kg)"         = "Lean\nmass",
    "Appendicular Lean Mass (kg)" = "App.\nlean mass",
    "Leg Extension (lbs)"         = "Leg\nextension"
  ),
  short_terms = c(
    "positive regulation of establishment of protein localization to mitochondrion" = "Protein localization to mitochondrion",
    "regulation of establishment of protein localization to mitochondrion"          = "Protein localization to mitochondrion",
    "proteasome-mediated ubiquitin-dependent protein catabolic process"             = "Proteasomal protein catabolism"
  ),
  fig_w            = 4.9,
  fig_h_base       = 1.25,
  fig_h_per_module = 0.32,
  base_size        = 9,
  cell_text_size   = 2.8,
  swatch_size      = 3.2
)
dir.create(config$fig_dir,  showWarnings = FALSE, recursive = TRUE)
dir.create(config$data_dir, showWarnings = FALSE, recursive = TRUE)

source(config$theme_file)

# --- 1: Load -----------------------------------------------------------------
for (f in c(config$report_rds, config$ora_xlsx)) {
  if (!file.exists(f)) stop("Missing ", f, " -- run 99_sensitivity_analysis/a_scripts/01_wgcna_blood_adjusted_muscle.R first.")
}
if (!file.exists(config$pheno_xlsx)) stop("Missing ", config$pheno_xlsx, " -- run fig_01_pheno.R first.")

rd      <- readRDS(config$report_rds)
me_long <- rd$me_long
ora_all <- read_excel(config$ora_xlsx, sheet = "all_modules")
pheno   <- read_excel(config$pheno_xlsx, sheet = "Long_Data") |>
  filter(variable_label %in% names(config$traits))

missing <- setdiff(names(config$traits), unique(pheno$variable_label))
if (length(missing) > 0) stop("Not in Long_Data: ", paste(missing, collapse = ", "))

stale <- setdiff(unique(ora_all$module), rd$module_membership$module)
if (length(stale) > 0) stop("ORA modules not in the current blood-adjusted network: ",
                            paste(stale, collapse = ", "), " -- re-run the WGCNA script.")

# --- 2: Change scores --------------------------------------------------------
d_me <- me_long |>
  filter(group %in% c(config$pre, config$post), module != "grey") |>
  dplyr::mutate(time = if_else(group == config$post, "post", "pre")) |>
  dplyr::select(pid, module, time, eigengene) |>
  distinct(pid, module, time, .keep_all = TRUE) |>
  pivot_wider(names_from = time, values_from = eigengene) |>
  filter(!is.na(pre), !is.na(post)) |>
  transmute(pid, module, d_me = post - pre)

d_trait <- pheno |>
  dplyr::select(pid = subject, variable_label, time, value) |>
  pivot_wider(names_from = time, values_from = value) |>
  filter(!is.na(PRE), !is.na(POST)) |>
  transmute(pid, variable_label, d_trait = POST - PRE)

paired <- inner_join(d_me, d_trait, by = "pid", relationship = "many-to-many")

# --- 3: Correlations ---------------------------------------------------------
cor_tbl <- paired |>
  group_by(module, variable_label) |>
  summarise(
    n = n(),
    r = stats::cor(d_me, d_trait, method = config$cor_method),
    p = suppressWarnings(stats::cor.test(d_me, d_trait, method = config$cor_method)$p.value),
    .groups = "drop") |>
  dplyr::mutate(fdr = p.adjust(p, method = "BH"),
                sig = if (config$sig_on == "fdr") fdr < config$sig_cut else p < config$sig_cut)

# --- 4: Row labels (top GO:BP term, as fig_99_I) + order ---------------------
top_bp <- ora_all |>
  group_by(module) |>
  arrange(p.adjust, pvalue, dplyr::desc(Count), .by_group = TRUE) |>
  slice_head(n = 1) |>
  ungroup() |>
  transmute(module, top_term = Description, top_padj = p.adjust)

row_info <- d_me |>
  group_by(module) |>
  summarise(median_d_me = stats::median(d_me), .groups = "drop") |>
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
  arrange(median_d_me)

n_by_trait <- cor_tbl |> distinct(variable_label, n)
col_labels <- setNames(
  paste0(config$traits[n_by_trait$variable_label], "\n(n = ", n_by_trait$n, ")"),
  n_by_trait$variable_label)

plot_df <- cor_tbl |>
  left_join(row_info |> dplyr::select(module, label), by = "module") |>
  dplyr::mutate(
    label = factor(label, levels = row_info$label),
    trait = factor(col_labels[variable_label], levels = col_labels[names(config$traits)]),
    cell  = paste0(sprintf("%.2f", r), if_else(sig, "*", "")),
    txt_col = if_else(abs(r) > 0.6, "white", "black"))

# --- 5: Plot -----------------------------------------------------------------
cor_sym  <- if (config$cor_method == "spearman") "Spearman" else "Pearson"
sig_note <- if (config$sig_on == "fdr") sprintf("* FDR < %.2f", config$sig_cut) else
            sprintf("* p < %.2f (unadjusted)", config$sig_cut)

swatch_df <- row_info |>
  dplyr::mutate(label = factor(label, levels = row_info$label))

p <- ggplot(plot_df, aes(x = trait, y = label)) +
  geom_tile(aes(fill = r), colour = "white", linewidth = 0.6) +
  geom_text(aes(label = cell, colour = txt_col), size = config$cell_text_size, fontface = "bold") +
  # module colour swatch left of each row
  geom_point(data = swatch_df, aes(x = 0.38, y = label, fill = NULL),
             colour = "grey20", fill = swatch_df$module, shape = 22,
             size = config$swatch_size, stroke = 0.25, inherit.aes = FALSE) +
  scale_fill_gradient2(low = colors$blue, mid = "white", high = colors$red,
                       midpoint = 0, limits = c(-1, 1), breaks = c(-1, 0, 1),
                       name = "r") +
  scale_colour_identity() +
  scale_x_discrete(position = "top", expand = expansion(add = c(0.35, 0))) +
  coord_cartesian(clip = "off") +
  labs(x = NULL, y = NULL,
       caption = paste0(cor_sym, " r: change in eigengene vs change in trait\n(post - pre), CRC survivors. ", sig_note)) +
  theme_cr(base_size = config$base_size, title_hjust = 0) +
  theme(
    axis.text       = element_text(colour = "black"),
    axis.text.y     = element_text(lineheight = 0.9, margin = margin(r = 8)),
    axis.text.x.top = element_text(lineheight = 0.9, size = config$base_size - 1),
    axis.ticks      = element_blank(),
    axis.line       = element_blank(),
    panel.grid      = element_blank(),
    legend.position = "right",
    legend.key.height = unit(0.4, "in"),
    legend.key.width  = unit(0.12, "in"),
    legend.title    = element_text(size = config$base_size - 1),
    legend.text     = element_text(size = config$base_size - 1),
    plot.caption    = element_text(size = config$base_size - 2, colour = "grey30", hjust = 0),
    plot.caption.position = "plot",
    plot.margin     = margin(4, 4, 2, 2)
  )

fig_h <- config$fig_h_base + config$fig_h_per_module * nrow(row_info)
out <- file.path(config$fig_dir, config$out_stem)
ggsave(paste0(out, ".pdf"), p, width = config$fig_w, height = fig_h, device = cairo_pdf)
ggsave(paste0(out, ".png"), p, width = config$fig_w, height = fig_h, dpi = 300, bg = "white")

# --- 6: Excel export ---------------------------------------------------------
wb <- createWorkbook()
addWorksheet(wb, "correlations")
writeData(wb, "correlations", cor_tbl |>
            left_join(row_info |> dplyr::select(module, top_GO_BP = top_term, median_d_me), by = "module") |>
            arrange(variable_label, p) |>
            transmute(module, top_GO_BP, trait = variable_label, n, r, p, fdr, sig, median_d_me))
addWorksheet(wb, "change_scores")
writeData(wb, "change_scores", paired |> arrange(variable_label, module, pid))
addWorksheet(wb, "README")
writeData(wb, "README", tibble(Note = c(
  "Blood-adjusted muscle WGCNA modules (01_wgcna_blood_adjusted_muscle.R).",
  paste0("d_me = eigengene ", config$post, " - ", config$pre, "; d_trait = POST - PRE from fig_01_pheno Long_Data."),
  "Only survivors with both muscle samples and both trait values are used (n per trait in 'n').",
  paste0("r = ", config$cor_method, " correlation; p from cor.test; fdr = BH across all module x trait tests."),
  paste0("sig flag in figure = ", config$sig_on, " < ", config$sig_cut, "."),
  paste("Generated by fig_99_J_wgcna_change_trait_heatmap.R on", Sys.Date())
)))
saveWorkbook(wb, file.path(config$data_dir, paste0(config$out_stem, ".xlsx")), overwrite = TRUE)

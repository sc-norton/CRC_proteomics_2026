# =============================================================================
# fig_99_K_wgcna_chemo_time.R
# TAMM / OMRF 2026 conference slides -- does time since chemotherapy relate to
# the BLOOD-ADJUSTED muscle WGCNA modules in CRC survivors?
#
# Three columns per module (heatmap, same rows/labels/order as fig_99_J):
#   1. "Change"            Spearman r, delta-ME (CRC_T2 - CRC_T1) vs years since
#                          chemo. Paired survivors only.
#   2. "Change | baseline" partial Spearman r of delta-ME vs years since chemo,
#                          controlling for pre-training ME. This is the
#                          "responsiveness" question: a person closer to chemo
#                          may simply start further from normal (more room to
#                          move, more regression to the mean), which column 1
#                          alone cannot separate from a true difference in
#                          response. Computed on ranks: residualise rank(delta)
#                          and rank(years) on rank(pre), correlate, t-test on
#                          n - 3 df.
#   3. "Baseline"          Spearman r, pre-training ME vs years since chemo
#                          (every CRC_T1 sample with a value -- includes
#                          survivors without a post sample). Asks whether the
#                          module still carries a treatment-time signature.
#
# Years since chemo is right-skewed in this cohort (most survivors 2-5 y, a few
# 10-24 y), so everything is rank-based. The xlsx also has the raw-scale
# ANCOVA (post ~ pre + years) for reference; with these leverage points, trust
# the rank results over it.
# Exploratory: n = 10 pairs, 7 modules x 3 tests; BH FDR across all 21 in xlsx.
# Outputs: fig_99_K_wgcna_chemo_time.pdf/.png + xlsx.
# =============================================================================

# --- 0: Setup ----------------------------------------------------------------
# dplyr::select/count/desc/first are namespaced on purpose: Bioconductor
# packages loaded in the same session (S4Vectors, IRanges, AnnotationDbi) mask them.
setwd(rprojroot::find_rstudio_root_file())
if (!requireNamespace("pacman", quietly = TRUE)) install.packages("pacman")
pacman::p_load(readxl, readr, dplyr, tidyr, tibble, stringr, purrr, ggplot2, scales, openxlsx)

# --- Configuration -----------------------------------------------------------
config <- list(
  report_rds = "99_sensitivity_analysis/c_data/wgcna_blood_adjusted/report_data_wgcna_blood_adjusted_muscle.rds",
  ora_xlsx   = "99_sensitivity_analysis/b_reports/wgcna_blood_adjusted/module_ora_muscle_bloodadj.xlsx",
  meta_csv   = "00_input/muscle/CRm_meta.csv",
  theme_file = "07_figures/a_scripts/00_theme.R",
  fig_dir    = "07_figures/fig_99_TAMM_OMRF_2026/b_figures",
  data_dir   = "07_figures/fig_99_TAMM_OMRF_2026/c_data",
  out_stem   = "fig_99_K_wgcna_chemo_time",
  pre        = "CRC_T1",
  post       = "CRC_T2",
  time_var   = "yrs_since_chemo",   # or "yrs_since_dx"
  time_label = "years since chemotherapy",
  sig_on     = "p",                 # "p" (raw, exploratory) or "fdr"
  sig_cut    = 0.05,
  ora_padj   = 0.05,
  wrap_width = 30,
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
rd      <- readRDS(config$report_rds)
me_long <- rd$me_long
ora_all <- read_excel(config$ora_xlsx, sheet = "all_modules")
meta    <- read_csv(config$meta_csv, show_col_types = FALSE)
if (!config$time_var %in% names(meta)) stop(config$time_var, " not in ", config$meta_csv)

stale <- setdiff(unique(ora_all$module), rd$module_membership$module)
if (length(stale) > 0) stop("ORA modules not in the current blood-adjusted network: ",
                            paste(stale, collapse = ", "), " -- re-run the WGCNA script.")

yrs <- meta |>
  dplyr::select(pid, years = all_of(config$time_var)) |>
  distinct() |>
  filter(!is.na(years))

# --- 2: Eigengenes: pre, post, change ----------------------------------------
me_wide <- me_long |>
  filter(group %in% c(config$pre, config$post), module != "grey") |>
  dplyr::mutate(time = if_else(group == config$post, "post", "pre")) |>
  dplyr::select(pid, module, time, eigengene) |>
  distinct(pid, module, time, .keep_all = TRUE) |>
  pivot_wider(names_from = time, values_from = eigengene) |>
  inner_join(yrs, by = "pid") |>
  dplyr::mutate(delta = post - pre)

# --- 3: Tests ----------------------------------------------------------------
spearman <- function(x, y) {
  ok <- complete.cases(x, y)
  ct <- suppressWarnings(stats::cor.test(x[ok], y[ok], method = "spearman"))
  tibble(n = sum(ok), r = unname(ct$estimate), p = ct$p.value)
}

# partial Spearman: correlation of rank residuals after regressing on rank(z)
partial_spearman <- function(x, y, z) {
  ok <- complete.cases(x, y, z)
  rx <- rank(x[ok]); ry <- rank(y[ok]); rz <- rank(z[ok])
  ex <- stats::resid(stats::lm(rx ~ rz)); ey <- stats::resid(stats::lm(ry ~ rz))
  r  <- stats::cor(ex, ey)
  n  <- sum(ok)
  t  <- r * sqrt((n - 3) / (1 - r^2))
  tibble(n = n, r = r, p = 2 * stats::pt(-abs(t), df = n - 3))
}

tests <- me_wide |>
  group_by(module) |>
  group_modify(\(d, key) {
    paired <- d |> filter(!is.na(pre), !is.na(post))
    bind_rows(
      spearman(paired$delta, paired$years)                      |> dplyr::mutate(test = "change"),
      partial_spearman(paired$delta, paired$years, paired$pre)  |> dplyr::mutate(test = "change_adj"),
      spearman(d$pre, d$years)                                  |> dplyr::mutate(test = "baseline")
    )
  }) |>
  ungroup() |>
  dplyr::mutate(fdr = p.adjust(p, method = "BH"),
                sig = if (config$sig_on == "fdr") fdr < config$sig_cut else p < config$sig_cut)

# raw-scale ANCOVA for reference only (xlsx)
ancova <- me_wide |>
  filter(!is.na(pre), !is.na(post)) |>
  group_by(module) |>
  group_modify(\(d, key) {
    fit <- stats::lm(post ~ pre + years, data = d)
    co  <- summary(fit)$coefficients
    tibble(n = nrow(d), beta_years = co["years", "Estimate"],
           se = co["years", "Std. Error"], p = co["years", "Pr(>|t|)"])
  }) |>
  ungroup()

# --- 4: Row labels (top GO:BP term) + order (median change, as fig_99_J) -----
top_bp <- ora_all |>
  group_by(module) |>
  arrange(p.adjust, pvalue, dplyr::desc(Count), .by_group = TRUE) |>
  slice_head(n = 1) |>
  ungroup() |>
  transmute(module, top_term = Description, top_padj = p.adjust)

row_info <- me_wide |>
  filter(!is.na(delta)) |>
  group_by(module) |>
  summarise(median_d_me = stats::median(delta), .groups = "drop") |>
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

n_by_test <- tests |> group_by(test) |> summarise(n = max(n), .groups = "drop")
col_base  <- c(change = "Change", change_adj = "Change |\nbaseline", baseline = "Baseline")
col_labels <- setNames(paste0(col_base[n_by_test$test], "\n(n = ", n_by_test$n, ")"), n_by_test$test)

plot_df <- tests |>
  left_join(row_info |> dplyr::select(module, label), by = "module") |>
  dplyr::mutate(
    label   = factor(label, levels = row_info$label),
    col     = factor(col_labels[test], levels = col_labels[names(col_base)]),
    cell    = paste0(sprintf("%.2f", r), if_else(sig, "*", "")),
    txt_col = if_else(abs(r) > 0.6, "white", "black"))

# --- 5: Plot -----------------------------------------------------------------
sig_note <- if (config$sig_on == "fdr") sprintf("* FDR < %.2f", config$sig_cut) else
            sprintf("* p < %.2f (unadjusted)", config$sig_cut)

swatch_df <- row_info |> dplyr::mutate(label = factor(label, levels = row_info$label))

p <- ggplot(plot_df, aes(x = col, y = label)) +
  geom_tile(aes(fill = r), colour = "white", linewidth = 0.6) +
  geom_text(aes(label = cell, colour = txt_col), size = config$cell_text_size, fontface = "bold") +
  geom_point(data = swatch_df, aes(x = 0.38, y = label),
             colour = "grey20", fill = swatch_df$module, shape = 22,
             size = config$swatch_size, stroke = 0.25, inherit.aes = FALSE) +
  scale_fill_gradient2(low = colors$blue, mid = "white", high = colors$red,
                       midpoint = 0, limits = c(-1, 1), breaks = c(-1, 0, 1), name = "r") +
  scale_colour_identity() +
  scale_x_discrete(position = "top", expand = expansion(add = c(0.35, 0))) +
  coord_cartesian(clip = "off") +
  labs(x = NULL, y = NULL,
       caption = paste0("Spearman r with ", config$time_label, ", CRC survivors.\n",
                        "Change | baseline = partial r adjusting for pre-training ME. ", sig_note)) +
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
addWorksheet(wb, "tests")
writeData(wb, "tests", tests |>
            left_join(row_info |> dplyr::select(module, top_GO_BP = top_term, median_d_me), by = "module") |>
            arrange(test, p) |>
            transmute(module, top_GO_BP, test, n, r, p, fdr, sig, median_d_me))
addWorksheet(wb, "ancova_raw_scale")
writeData(wb, "ancova_raw_scale", ancova |> dplyr::mutate(fdr = p.adjust(p, method = "BH")) |> arrange(p))
addWorksheet(wb, "per_subject")
writeData(wb, "per_subject", me_wide |> arrange(module, years))
addWorksheet(wb, "README")
writeData(wb, "README", tibble(Note = c(
  "Blood-adjusted muscle WGCNA modules (01_wgcna_blood_adjusted_muscle.R).",
  paste0("years = ", config$time_var, " from ", config$meta_csv, "."),
  "change: Spearman r, delta-ME (post - pre) vs years; paired survivors only.",
  "change_adj: partial Spearman r, delta-ME vs years controlling for pre-ME (rank residuals; t-test, n - 3 df).",
  "baseline: Spearman r, pre-ME vs years; all CRC_T1 samples with a value.",
  "fdr = BH across all module x test rows. ancova_raw_scale = lm(post ~ pre + years), reference only (leverage from long-term survivors).",
  paste("Generated by fig_99_K_wgcna_chemo_time.R on", Sys.Date())
)))
saveWorkbook(wb, file.path(config$data_dir, paste0(config$out_stem, ".xlsx")), overwrite = TRUE)

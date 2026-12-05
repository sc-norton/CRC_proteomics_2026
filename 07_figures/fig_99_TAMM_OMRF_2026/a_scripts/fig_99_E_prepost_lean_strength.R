# =============================================================================
# fig_99_E_prepost_lean_strength.R
# TAMM / OMRF 2026 conference slides -- PRE/POST lean body mass, appendicular
# lean mass and leg extension strength (CRC survivors, CRE + PLA pooled).
#
# Slide version of three panels from fig_01_pheno's fig_anova_pooled_prepost.
# Nothing is refit here: every number is read from fig_01_pheno.R's export
# (07_figures/fig_01_pheno/c_data/phenotypic_overview_data.xlsx), so the
# slide matches the manuscript figure exactly. Re-run fig_01_pheno.R first if
# the phenotype data change.
#   Bars + error bars : ANOVA_Pooled_Means  -- mixed model value ~ group * time
#                       + (1 | subject), Kenward-Roger df; PRE/POST means
#                       averaged over CRE and PLA, 95% CI
#   Change label      : ANOVA_Pooled_Change -- POST - PRE estimate and p
#                       (Time effect)
#   Points / lines    : Long_Data -- individual participants, all available
#                       observations; lines join participants with both
#
# Two figures:
#   fig_99_E_prepost_lean_strength  -- PRE/POST bars (as in fig_01)
#   fig_99_E_change_lean_strength   -- POST - PRE change: model mean change
#       +/- 95% CI (same ANOVA_Pooled_Change numbers) over each paired
#       participant's change, against a zero line. Makes the tested quantity
#       visible without truncating a bar axis. Individual points = paired
#       participants only; the model estimate also uses unpaired observations.
# =============================================================================

# --- 0: Setup ----------------------------------------------------------------
# dplyr::select/count are namespaced on purpose: Bioconductor packages loaded
# in the same session (S4Vectors, IRanges, AnnotationDbi) mask the dplyr versions.
setwd(rprojroot::find_rstudio_root_file())
if (!requireNamespace("pacman", quietly = TRUE)) install.packages("pacman")
pacman::p_load(readxl, dplyr, tidyr, tibble, purrr, ggplot2, scales, openxlsx)

# --- Configuration -----------------------------------------------------------
config <- list(
  pheno_xlsx = "07_figures/fig_01_pheno/c_data/phenotypic_overview_data.xlsx",
  theme_file = "07_figures/a_scripts/00_theme.R",
  fig_dir    = "07_figures/fig_99_TAMM_OMRF_2026/b_figures",
  data_dir   = "07_figures/fig_99_TAMM_OMRF_2026/c_data",
  out_stem   = "fig_99_E_prepost_lean_strength",
  # variable_label in the export -> panel title on the slide ; unit for the
  # change label. Titles kept to two lines each so panel tops line up.
  outcomes = tribble(
    ~variable_label,                ~panel,                     ~unit,
    "Lean Body Mass (kg)",          "Lean Body\nMass (kg)",        "kg",
    "Appendicular Lean Mass (kg)",  "Appendicular\nLean Mass (kg)", "kg",
    "Leg Extension (lbs)",          "Leg Extension\n(lbs)",        "lbs"
  ),
  # Sizing (inches; base_size in pt, label_size in mm)
  fig_w      = 6,
  fig_h      = 2.4,
  base_size  = 11,
  label_size = 3.3,
  jitter     = 0.10
)
dir.create(config$fig_dir,  showWarnings = FALSE, recursive = TRUE)
dir.create(config$data_dir, showWarnings = FALSE, recursive = TRUE)

source(config$theme_file)

TIME_FILL <- c(PRE = colors$gray, POST = colors$gray_dark)

# --- 1: Load data ------------------------------------------------------------
read_sheet <- function(sheet) {
  read_excel(config$pheno_xlsx, sheet = sheet) |>
    filter(variable_label %in% config$outcomes$variable_label)
}
pooled_means  <- read_sheet("ANOVA_Pooled_Means")
pooled_change <- read_sheet("ANOVA_Pooled_Change")
long_data     <- read_sheet("Long_Data")

missing <- setdiff(config$outcomes$variable_label, pooled_means$variable_label)
if (length(missing) > 0) stop("Not in ", config$pheno_xlsx, ": ", paste(missing, collapse = ", "))

# --- 2: Data prep ------------------------------------------------------------
panel_levels <- config$outcomes$panel
add_panel <- function(df) {
  df |>
    left_join(config$outcomes, by = "variable_label") |>
    mutate(panel = factor(panel, levels = panel_levels))
}

est_df <- pooled_means |>
  mutate(time = factor(time, levels = c("PRE", "POST")),
         x    = as.integer(time)) |>
  add_panel()

set.seed(1)
raw_df <- long_data |>
  filter(!is.na(value)) |>
  mutate(time = factor(time, levels = c("PRE", "POST"))) |>
  group_by(subject) |>
  mutate(jit = runif(1, -config$jitter, config$jitter)) |>
  ungroup() |>
  mutate(x = as.integer(time) + jit) |>
  add_panel()

fmt_p <- function(p) if_else(p < 0.001, "p < 0.001", sprintf("p = %.3f", p))

# Change label sits on a bracket above the highest point / CI in each panel
lab_df <- pooled_change |>
  add_panel() |>
  left_join(
    bind_rows(est_df |> transmute(panel, y = upper.CL),
              raw_df |> transmute(panel, y = value)) |>
      group_by(panel) |>
      summarise(y_top = max(y), .groups = "drop"),
    by = "panel"
  ) |>
  mutate(
    label  = sprintf("%+.1f %s, %s", estimate, unit, fmt_p(p.value)),
    sig    = p.value < 0.05,
    y_tick = y_top * 1.04,
    y_br   = y_top * 1.08,
    y_lab  = y_top * 1.10
  )

n_df <- raw_df |>
  dplyr::count(panel, time) |>
  group_by(panel) |>
  summarise(n_label = if (n_distinct(n) == 1) sprintf("n = %d", n[1])
                      else sprintf("n = %d PRE / %d POST", n[time == "PRE"], n[time == "POST"]),
            .groups = "drop")

# --- 3: Plot -----------------------------------------------------------------
build_prepost_plot <- function(est_df, raw_df, lab_df) {
  ggplot(est_df, aes(x = x, y = estimate)) +
    geom_col(aes(fill = time), width = 0.62, colour = "black", linewidth = 0.3) +
    geom_line(data = raw_df, aes(x = x, y = value, group = subject),
              colour = colors$gray_dark, alpha = 0.35, linewidth = 0.35) +
    geom_point(data = raw_df, aes(x = x, y = value),
               shape = 21, size = 1.6, fill = "white", colour = colors$gray_dark, stroke = 0.4) +
    geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL), width = 0.16, linewidth = 0.6) +
    geom_segment(data = lab_df, aes(x = 1, xend = 2, y = y_br, yend = y_br),
                 inherit.aes = FALSE, linewidth = 0.4) +
    geom_segment(data = lab_df, aes(x = 1, xend = 1, y = y_tick, yend = y_br),
                 inherit.aes = FALSE, linewidth = 0.4) +
    geom_segment(data = lab_df, aes(x = 2, xend = 2, y = y_tick, yend = y_br),
                 inherit.aes = FALSE, linewidth = 0.4) +
    geom_text(data = lab_df,
              aes(x = 1.5, y = y_lab, label = label,
                  fontface = if_else(sig, "bold", "plain")),
              inherit.aes = FALSE, vjust = 0, size = config$label_size) +
    scale_fill_manual(values = TIME_FILL, guide = "none") +
    scale_x_continuous(breaks = 1:2, labels = c("PRE", "POST"),
                       expand = expansion(add = 0.45)) +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.12)),
                       breaks = breaks_pretty(n = 4)) +
    facet_wrap(~ panel, nrow = 1, scales = "free_y") +
    labs(x = NULL, y = NULL) +
    theme_cr(base_size = config$base_size) +
    theme(
      strip.background = element_blank(),
      strip.text       = element_text(size = config$base_size, lineheight = 0.9,
                                      margin = margin(b = 2)),
      axis.text        = element_text(colour = "black"),
      axis.ticks.x     = element_blank(),
      panel.spacing    = unit(1.2, "lines"),
      plot.margin      = margin(4, 6, 2, 2)
    )
}

fig_e <- build_prepost_plot(est_df, raw_df, lab_df)

# --- 3b: Change figure -----------------------------------------------------------
set.seed(2)
chg_ind <- long_data |>
  filter(!is.na(value)) |>
  pivot_wider(id_cols = c(subject, group, variable_label),
              names_from = time, values_from = value) |>
  filter(!is.na(PRE), !is.na(POST)) |>
  mutate(change = POST - PRE,
         x      = 1 + runif(n(), -0.16, 0.16)) |>
  add_panel()

chg_est <- pooled_change |>
  add_panel() |>
  left_join(chg_ind |> group_by(panel) |>
              summarise(y_top = max(change), y_bot = min(change), .groups = "drop"),
            by = "panel") |>
  mutate(
    y_top  = pmax(y_top, upper.CL),
    label  = sprintf("%+.1f %s\n%s", estimate, unit, fmt_p(p.value)),
    sig    = p.value < 0.05,
    # blank layer: headroom for the label + symmetric-ish room below zero
    y_lab  = y_top + 0.06 * (y_top - pmin(y_bot, 0))
  )

build_change_plot <- function(chg_est, chg_ind) {
  ggplot(chg_est, aes(x = 1, y = estimate)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.4) +
    geom_point(data = chg_ind, aes(x = x, y = change),
               shape = 21, size = 1.8, fill = "white", colour = colors$gray_dark,
               stroke = 0.4, inherit.aes = FALSE) +
    geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL), width = 0.12, linewidth = 0.7) +
    geom_point(aes(fill = sig), shape = 23, size = 3.6, colour = "black", stroke = 0.5) +
    geom_text(aes(y = y_lab, label = label, fontface = if_else(sig, "bold", "plain")),
              vjust = 0, size = config$label_size, lineheight = 0.95) +
    scale_fill_manual(values = c(`TRUE` = colors$gray_dark, `FALSE` = "white"), guide = "none") +
    scale_x_continuous(limits = c(0.5, 1.5), breaks = NULL) +
    scale_y_continuous(expand = expansion(mult = c(0.06, 0.18)),
                       breaks = breaks_pretty(n = 5)) +
    facet_wrap(~ panel, nrow = 1, scales = "free_y") +
    labs(x = NULL, y = "Change (POST \u2212 PRE)") +
    theme_cr(base_size = config$base_size) +
    theme(
      strip.background = element_blank(),
      strip.text       = element_text(size = config$base_size, lineheight = 0.9,
                                      margin = margin(b = 2)),
      axis.text        = element_text(colour = "black"),
      axis.title.y     = element_text(size = config$base_size),
      panel.spacing    = unit(1.2, "lines"),
      plot.margin      = margin(4, 6, 2, 2)
    )
}

fig_e_change <- build_change_plot(chg_est, chg_ind)

# --- 4: Save -----------------------------------------------------------------
save_fig <- function(p, stem) {
  out <- file.path(config$fig_dir, stem)
  ggsave(paste0(out, ".pdf"), p, width = config$fig_w, height = config$fig_h,
         device = cairo_pdf)
  ggsave(paste0(out, ".png"), p, width = config$fig_w, height = config$fig_h,
         dpi = 300, bg = "white")
}
save_fig(fig_e,        config$out_stem)
save_fig(fig_e_change, sub("_prepost_", "_change_", config$out_stem))

# --- 5: Excel export ---------------------------------------------------------
wb <- createWorkbook()
addWorksheet(wb, "Pooled_PrePost")
writeData(wb, "Pooled_PrePost", est_df |>
            transmute(outcome = variable_label, time, estimate, SE, df,
                      lower.CL, upper.CL) |>
            arrange(outcome, time))
addWorksheet(wb, "Pooled_Change")
writeData(wb, "Pooled_Change", lab_df |>
            left_join(n_df, by = "panel") |>
            transmute(outcome = variable_label, contrast, estimate, SE, df,
                      lower.CL, upper.CL, t.ratio, p.value, n = n_label))
addWorksheet(wb, "Individual_Data")
writeData(wb, "Individual_Data", raw_df |>
            transmute(subject, group, outcome = variable_label, time, value) |>
            arrange(outcome, subject, time))
addWorksheet(wb, "Individual_Change")
writeData(wb, "Individual_Change", chg_ind |>
            transmute(subject, group, outcome = variable_label, PRE, POST, change) |>
            arrange(outcome, subject))
addWorksheet(wb, "README")
writeData(wb, "README", tibble(Note = c(
  "CRC survivors, CRE + PLA pooled. Values copied from fig_01_pheno.R output (no refitting).",
  "Mixed model: value ~ group * time + (1 | subject), Kenward-Roger df; PRE/POST means and POST - PRE change averaged with equal weight over CRE and PLA, 95% CI.",
  "Change figure: diamond = model POST - PRE (95% CI), points = paired participants' observed change.",
  "p = Time effect, uncorrected (pre-specified outcome battery). No non-training control arm: change is change during RET, not an isolated causal effect.",
  paste("Source:", config$pheno_xlsx),
  paste("Generated by fig_99_E_prepost_lean_strength.R on", Sys.Date())
)))
saveWorkbook(wb, file.path(config$data_dir, paste0(config$out_stem, ".xlsx")),
             overwrite = TRUE)

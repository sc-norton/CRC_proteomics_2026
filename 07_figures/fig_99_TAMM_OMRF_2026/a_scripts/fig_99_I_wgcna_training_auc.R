# =============================================================================
# fig_99_I_wgcna_training_auc.R
# TAMM / OMRF 2026 conference slides -- BLOOD-ADJUSTED muscle WGCNA modules,
# pre vs post training in CRC survivors (CRC_T1 -> CRC_T2).
#
# Same layout as fig_99_D (one bar per module, module colour, top GO:BP term
# as the label, bars drawn from 0.5) but:
#   * modules = blood-adjusted network from
#     99_sensitivity_analysis/a_scripts/01_wgcna_blood_adjusted_muscle.R
#   * x = training AUC instead of CRC vs CTL. Two definitions (config$auc_type):
#       "paired"   (default) -- P(post > pre) within subject: the share of
#                  paired subjects whose eigengene rose (ties count 0.5).
#                  The paired analogue of an AUC; 0.5 = no change. Test:
#                  Wilcoxon signed-rank on the per-subject change, BH across
#                  modules. With 10 pairs it moves in steps of 0.1.
#       "unpaired" -- ordinary ROC AUC, CRC_T2 vs CRC_T1 samples (DeLong CI),
#                  Wilcoxon rank-sum. Uses every sample but IGNORES the
#                  pairing, so between-subject differences dilute it; the
#                  WGCNA script itself avoids this for Training for that reason.
#       "rank"     -- rank-weighted paired AUC = W+ / (n(n+1)/2), i.e. the
#                  matched-pairs rank-biserial r rescaled to (r + 1) / 2.
#                  Same pairs and same signed-rank test as "paired", but each
#                  subject's change is weighted by the rank of its size, so it
#                  moves in steps of 1/55 (10 pairs) instead of 0.1. CI =
#                  percentile bootstrap over subjects.
#   * * = FDR < 0.05; bar-end label shows the value (and n up / n for paired).
#
# Blood content is the same before and after training (~39 vs 40%), so this
# contrast does not depend on the blood adjustment's extrapolation.
# Outputs: fig_99_I_wgcna_training_auc_<auc_type>.pdf/.png + xlsx; plus
# fig_99_I_wgcna_training_auc_<auc_type>_<focus modules>.pdf/.png showing only
# config$focus_modules with the FDR in the label (FDR still across all modules).
# =============================================================================

# --- 0: Setup ----------------------------------------------------------------
# dplyr::select/count/desc/first are namespaced on purpose: Bioconductor
# packages loaded in the same session (S4Vectors, IRanges, AnnotationDbi) mask them.
setwd(rprojroot::find_rstudio_root_file())
if (!requireNamespace("pacman", quietly = TRUE)) install.packages("pacman")
pacman::p_load(readxl, dplyr, tidyr, tibble, stringr, purrr, ggplot2, scales, openxlsx, pROC)

# --- Configuration -----------------------------------------------------------
config <- list(
  report_rds = "99_sensitivity_analysis/c_data/wgcna_blood_adjusted/report_data_wgcna_blood_adjusted_muscle.rds",
  ora_xlsx   = "99_sensitivity_analysis/b_reports/wgcna_blood_adjusted/module_ora_muscle_bloodadj.xlsx",
  theme_file = "07_figures/a_scripts/00_theme.R",
  fig_dir    = "07_figures/fig_99_TAMM_OMRF_2026/b_figures",
  data_dir   = "07_figures/fig_99_TAMM_OMRF_2026/c_data",
  out_stem   = "fig_99_I_wgcna_training_auc",
  auc_type   = c("paired", "unpaired", "rank"),   # any subset; each saved separately
  n_boot     = 2000,                     # bootstrap reps for the "rank" CI
  seed       = 26,
  pre        = "CRC_T1",
  post       = "CRC_T2",
  ora_padj   = 0.05,
  wrap_width = 30,
  # shorter display names for long GO terms (keyed by ORA Description)
  short_terms = c(
    "positive regulation of establishment of protein localization to mitochondrion" = "Protein localization to mitochondrion",
    "regulation of establishment of protein localization to mitochondrion"          = "Protein localization to mitochondrion",
    "proteasome-mediated ubiquitin-dependent protein catabolic process"             = "Proteasomal protein catabolism"
  ),
  fig_w            = 4.6,
  fig_h_base       = 0.45,
  fig_h_per_module = 0.25,
  base_size        = 9,
  value_size       = 2.8,
  # Focus figure: only these modules, labelled with FDR (FDR is still BH
  # across ALL modules, so it matches the full figure). NULL = skip.
  # Saved as fig_99_I_wgcna_training_auc_<type>_<modules>.
  focus_modules    = c("brown"),
  focus_fig_w      = 4.2,
  focus_caption    = TRUE     # "FDR: BH across all n modules" under the plot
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

modules <- setdiff(unique(me_long$module), "grey")
stale <- setdiff(unique(ora_all$module), rd$module_membership$module)
if (length(stale) > 0) stop("ORA modules not in the current blood-adjusted network: ",
                            paste(stale, collapse = ", "), " -- re-run the WGCNA script.")

# --- 2: Training AUC per module ---------------------------------------------
pre_post <- me_long |>
  filter(group %in% c(config$pre, config$post)) |>
  dplyr::mutate(time = if_else(group == config$post, "post", "pre"))

paired_auc <- function(mod) {
  w <- pre_post |>
    filter(module == mod) |>
    dplyr::select(pid, time, eigengene) |>
    distinct(pid, time, .keep_all = TRUE) |>
    pivot_wider(names_from = time, values_from = eigengene) |>
    filter(!is.na(pre), !is.na(post))
  d <- w$post - w$pre
  ci <- stats::binom.test(sum(d > 0), length(d))$conf.int
  tibble(module = mod, n = length(d), n_up = sum(d > 0),
         auc = mean(d > 0) + 0.5 * mean(d == 0),
         ci_lo = ci[1], ci_hi = ci[2],            # exact binomial CI on share rising
         median_change = stats::median(d),
         p = stats::wilcox.test(d, mu = 0)$p.value)
}

# rank-weighted version: W+ / total rank sum (zeros dropped, as in wilcox.test)
rank_auc_stat <- function(d) {
  d <- d[d != 0]
  if (length(d) == 0) return(0.5)
  r <- rank(abs(d))
  sum(r[d > 0]) / sum(r)
}

rank_auc <- function(mod) {
  w <- pre_post |>
    filter(module == mod) |>
    dplyr::select(pid, time, eigengene) |>
    distinct(pid, time, .keep_all = TRUE) |>
    pivot_wider(names_from = time, values_from = eigengene) |>
    filter(!is.na(pre), !is.na(post))
  d <- w$post - w$pre
  set.seed(config$seed)
  boot <- replicate(config$n_boot, rank_auc_stat(sample(d, replace = TRUE)))
  ci <- stats::quantile(boot, c(0.025, 0.975), names = FALSE)
  tibble(module = mod, n = length(d), n_up = sum(d > 0),
         auc = rank_auc_stat(d),
         ci_lo = ci[1], ci_hi = ci[2],            # percentile bootstrap over subjects
         median_change = stats::median(d),
         p = stats::wilcox.test(d, mu = 0)$p.value)
}

unpaired_auc <- function(mod) {
  df <- pre_post |> filter(module == mod)
  r  <- pROC::roc(df$time == "post", df$eigengene, levels = c(FALSE, TRUE),
                  direction = "<", ci = TRUE, quiet = TRUE)
  tibble(module = mod, n = nrow(df), n_up = NA_integer_,
         auc = as.numeric(r$auc), ci_lo = r$ci[1], ci_hi = r$ci[3],
         median_change = NA_real_,
         p = stats::wilcox.test(eigengene ~ time, data = df)$p.value)
}

# --- 3: Labels: top GO:BP term per module ------------------------------------
top_bp <- ora_all |>
  group_by(module) |>
  arrange(p.adjust, pvalue, dplyr::desc(Count), .by_group = TRUE) |>
  slice_head(n = 1) |>
  ungroup() |>
  transmute(module, top_term = Description, top_padj = p.adjust, top_GeneRatio = GeneRatio)

prep_plot_df <- function(auc_tbl) {
  auc_tbl |>
    dplyr::mutate(fdr = p.adjust(p, method = "BH"), sig = fdr < 0.05) |>
    left_join(top_bp, by = "module") |>
    dplyr::mutate(
      enriched = !is.na(top_padj) & top_padj < config$ora_padj,
      top_disp = coalesce(unname(config$short_terms[top_term]), top_term),
      term     = if_else(enriched,
                         paste0(toupper(substr(top_disp, 1, 1)), substring(top_disp, 2)),
                         paste0("No enriched term (", module, ")")),
      term     = if_else(duplicated(term) | duplicated(term, fromLast = TRUE),
                         paste0(term, " (", module, ")"), term),
      label    = str_wrap(term, config$wrap_width),
      label    = factor(label, levels = label[order(auc)]),
      value_lab = paste0(sprintf("%.2f", auc),
                         if_else(is.na(n_up), "", sprintf(" (%d/%d)", n_up, n)),
                         if_else(sig, "*", ""))
    )
}

# --- 4: Plot -----------------------------------------------------------------
build_training_bar <- function(df, auc_type, focus = FALSE, n_modules = nrow(df)) {
  n   <- nrow(df)
  pad <- 0.02
  # focus figure: value + FDR label sits in the empty half (other side of 0.5)
  # so a low bar's long label never runs into the axis text
  lab_x     <- if (focus) if_else(df$auc >= 0.5, 0.48, 0.52) else if_else(df$auc >= 0.5, df$auc + pad, df$auc - pad)
  lab_hjust <- if (focus) if_else(df$auc >= 0.5, 1, 0)       else if_else(df$auc >= 0.5, 0, 1)
  df <- df |> dplyr::mutate(lab_x = lab_x, lab_hjust = lab_hjust)
  ggplot(df, aes(y = label)) +
    geom_vline(xintercept = 0.5, linewidth = 0.4, colour = "grey40") +
    geom_rect(aes(xmin = 0.5, xmax = auc,
                  ymin = as.numeric(label) - 0.36, ymax = as.numeric(label) + 0.36,
                  fill = module),
              colour = "grey20", linewidth = 0.25) +
    geom_text(aes(x = lab_x, hjust = lab_hjust, label = value_lab),
              size = config$value_size, fontface = "bold", lineheight = 0.9) +
    annotate("text", x = c(0.48, 0.52), y = n + 0.75,
             label = c("Lower after training", "Higher after training"),
             hjust = c(1, 0), size = config$value_size, colour = "grey30", fontface = "italic") +
    scale_fill_identity() +
    scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25),
                       # room left of 0 for labels like "0.10 (1/10)" on low bars
                       expand = expansion(add = c(if (!focus && auc_type %in% c("paired", "rank")) 0.30 else 0.14, 0.14))) +
    scale_y_discrete(expand = expansion(add = c(0.6, 1.0))) +
    coord_cartesian(clip = "off") +
    labs(x = switch(auc_type,
                    paired   = "Paired AUC: P(post > pre), CRC survivors",
                    rank     = "Rank-weighted paired AUC, CRC survivors",
                    unpaired = "AUC: CRC+RET vs CRC (unpaired)"),
         y = NULL,
         caption = if (focus && config$focus_caption)
           sprintf("FDR: %s, BH across all %d modules", if (auc_type == "unpaired") "Wilcoxon rank-sum" else "Wilcoxon signed-rank", n_modules)
           else NULL) +
    theme_cr(base_size = config$base_size, title_hjust = 0) +
    theme(
      axis.text    = element_text(colour = "black"),
      axis.text.y  = element_text(lineheight = 0.9, size = config$base_size),
      axis.ticks.y = element_blank(),
      axis.line.y  = element_blank(),
      plot.caption = element_text(size = config$base_size - 2, colour = "grey30", hjust = 0),
      plot.caption.position = "plot",
      plot.margin  = margin(4, 10, 2, 2)
    )
}

fmt_fdr <- function(x) if_else(x < 0.001, "< 0.001", sprintf("= %.3f", x))

# --- 5: Build + save ---------------------------------------------------------
results <- map(set_names(config$auc_type), \(at) {
  fn <- switch(at, paired = paired_auc, unpaired = unpaired_auc, rank = rank_auc,
               stop("auc_type must be 'paired', 'unpaired' or 'rank'"))
  df <- prep_plot_df(map_dfr(modules, fn))
  p  <- build_training_bar(df, at)
  fig_h <- config$fig_h_base + config$fig_h_per_module * nrow(df)
  out <- file.path(config$fig_dir, paste0(config$out_stem, "_", at))
  ggsave(paste0(out, ".pdf"), p, width = config$fig_w, height = fig_h, device = cairo_pdf)
  ggsave(paste0(out, ".png"), p, width = config$fig_w, height = fig_h, dpi = 300, bg = "white")

  # focus figure (subset of modules, FDR in the label)
  if (length(config$focus_modules) > 0) {
    miss <- setdiff(config$focus_modules, df$module)
    if (length(miss) > 0) stop("focus_modules not in the network: ", paste(miss, collapse = ", "))
    df_f <- df |>
      filter(module %in% config$focus_modules) |>
      dplyr::mutate(label = droplevels(label),
                    value_lab = paste0(sprintf("%.2f", auc),
                                       if_else(is.na(n_up), "", sprintf(" (%d/%d)", n_up, n)),
                                       "\nFDR ", fmt_fdr(fdr)))
    p_f <- build_training_bar(df_f, at, focus = TRUE, n_modules = nrow(df))
    fig_h_f <- config$fig_h_base + 0.45 * nrow(df_f) + if (config$focus_caption) 0.15 else 0
    out_f <- paste0(out, "_", paste(config$focus_modules, collapse = "_"))
    ggsave(paste0(out_f, ".pdf"), p_f, width = config$focus_fig_w, height = fig_h_f, device = cairo_pdf)
    ggsave(paste0(out_f, ".png"), p_f, width = config$focus_fig_w, height = fig_h_f, dpi = 300, bg = "white")
  }
  df
})

# --- 6: Excel export ---------------------------------------------------------
wb <- createWorkbook()
iwalk(results, \(df, at) {
  addWorksheet(wb, at)
  writeData(wb, at, df |>
              arrange(dplyr::desc(auc)) |>
              transmute(module, n, n_up, auc, ci_lo, ci_hi, median_change, p, fdr, sig,
                        top_GO_BP = top_term, top_padj, top_GeneRatio, shown_in_figure = enriched))
})
addWorksheet(wb, "README")
writeData(wb, "README", tibble(Note = c(
  "Blood-adjusted muscle WGCNA modules (01_wgcna_blood_adjusted_muscle.R); eigengene change with training in CRC survivors.",
  "paired: auc = share of paired subjects whose eigengene rose (ties 0.5); CI = exact binomial; p = Wilcoxon signed-rank; BH across modules.",
  "rank: auc = W+ / (n(n+1)/2) = (matched-pairs rank-biserial r + 1) / 2; weights each subject's change by its rank; CI = percentile bootstrap over subjects; p = Wilcoxon signed-rank (same as paired); BH across modules.",
  "unpaired: ROC AUC CRC_T2 vs CRC_T1 samples, DeLong CI, Wilcoxon rank-sum; ignores pairing.",
  "top_GO_BP = lowest p.adjust GO:BP ORA term per module (ties: raw p, then Count).",
  paste("Generated by fig_99_I_wgcna_training_auc.R on", Sys.Date())
)))
saveWorkbook(wb, file.path(config$data_dir, paste0(config$out_stem, ".xlsx")), overwrite = TRUE)

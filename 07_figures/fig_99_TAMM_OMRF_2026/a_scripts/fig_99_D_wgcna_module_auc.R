# =============================================================================
# fig_99_D_wgcna_module_auc.R
# TAMM / OMRF 2026 conference slides -- small summary of WGCNA modules,
# one figure per tissue (muscle, plasma).
#
# One horizontal bar per module (filled with the module's own colour):
#   x = module-eigengene AUC for CRC vs CTL (the "Cancer" contrast,
#       CRC_T1 vs CTL_T1; 0.5 = no separation, > 0.5 = higher in CRC)
#   y = the module's top GO:BP ORA term (lowest p.adjust; ties broken by
#       raw p-value, then gene count). Modules whose best term is not
#       significant (p.adjust >= config$ora_padj) or that have no ORA
#       result are labelled "No enriched term (<module>)".
# Bars are drawn from 0.5, not 0, so a strongly LOWER-in-CRC module (AUC
# near 0) reads as a long bar to the left instead of a stub.
# * = Wilcoxon BH FDR < 0.05 (the 'sig' column from 04_wgcna_<tissue>.R 6f).
#
# Inputs, written by 05_wgcna/a_scripts/<tissue>/04_wgcna_<tissue>.R
# (paths per tissue in config$tissues -- the two scripts use different
# out_root folders). Before plotting, each tissue's ORA is checked against
# its current module membership; if the ORA is from an older network (a
# module that no longer exists, or more mapped genes than the module now
# has) that tissue is SKIPPED with a warning -- re-run the WGCNA script.
#
# Outputs: fig_99_D_wgcna_module_auc_<tissue>.pdf/.png, one xlsx (a sheet
# per tissue).
# =============================================================================

# --- 0: Setup ----------------------------------------------------------------
# dplyr::first/desc/select/count are namespaced on purpose: Bioconductor
# packages loaded in the same session (S4Vectors, IRanges, AnnotationDbi --
# e.g. after running the WGCNA scripts) mask the dplyr versions.
setwd(rprojroot::find_rstudio_root_file())
if (!requireNamespace("pacman", quietly = TRUE)) install.packages("pacman")
pacman::p_load(readxl, dplyr, tidyr, tibble, stringr, purrr, ggplot2, scales, openxlsx)

# --- Configuration -----------------------------------------------------------
config <- list(
  tissues = list(
    muscle = list(
      auc_xlsx = "05_wgcna/b_reports/02_eigengenes/module_auc_muscle.xlsx",
      ora_xlsx = "05_wgcna/04_ora/module_ora_muscle.xlsx",
      mm_xlsx  = "05_wgcna/b_reports/01_network/module_membership_muscle.xlsx"
    ),
    plasma = list(
      auc_xlsx = "05_wgcna/02_eigengenes/module_auc_plasma.xlsx",
      ora_xlsx = "05_wgcna/04_ora/module_ora_plasma.xlsx",
      mm_xlsx  = "05_wgcna/01_network/module_membership_plasma.xlsx"
    )
  ),
  theme_file  = "07_figures/a_scripts/00_theme.R",
  fig_dir     = "07_figures/fig_99_TAMM_OMRF_2026/b_figures",
  data_dir    = "07_figures/fig_99_TAMM_OMRF_2026/c_data",
  out_stem    = "fig_99_D_wgcna_module_auc",
  contrast    = "Cancer",   # CRC_T1 vs CTL_T1 (named_contrast in AUC file)
  ora_padj    = 0.05,       # top term must pass this to be shown
  wrap_width  = 30,         # characters before a pathway label wraps
  # Sizing: width fixed; height = fig_h_base + fig_h_per_module * n modules
  # (6 muscle modules -> 2.8 in). base_size in pt, value_size in mm.
  fig_w            = 4.6,
  fig_h_base       = 0.6,
  fig_h_per_module = 0.3,
  base_size        = 9,
  value_size       = 2.8
)
dir.create(config$fig_dir,  showWarnings = FALSE, recursive = TRUE)
dir.create(config$data_dir, showWarnings = FALSE, recursive = TRUE)

source(config$theme_file)

# --- 1: Load + check inputs ---------------------------------------------------
# Returns NULL (with a warning) if this tissue's inputs are missing or stale.
load_tissue <- function(paths, tissue) {
  absent <- unlist(paths)[!file.exists(unlist(paths))]
  if (length(absent) > 0) {
    warning(tissue, ": skipped -- input file(s) not found: ",
            paste(absent, collapse = ", "),
            ". Run 05_wgcna/a_scripts/", tissue, "/04_wgcna_", tissue, ".R first.",
            call. = FALSE)
    return(NULL)
  }

  module_auc <- read_excel(paths$auc_xlsx, sheet = "module_auc") |>
    filter(named_contrast == config$contrast)
  ora_all <- read_excel(paths$ora_xlsx, sheet = "all_modules")
  mm      <- read_excel(paths$mm_xlsx, sheet = 1) |> dplyr::count(module, name = "n_proteins")

  # Staleness checks: ORA must describe the CURRENT modules
  ora_check <- ora_all |>
    group_by(module) |>
    summarise(n_mapped = as.integer(sub(".*/", "", dplyr::first(GeneRatio))), .groups = "drop") |>
    left_join(mm, by = "module")
  stale <- ora_check |> filter(is.na(n_proteins) | n_mapped > n_proteins)
  if (nrow(stale) > 0 || !all(module_auc$module %in% mm$module)) {
    warning(tissue, ": skipped -- ORA/AUC files don't match the current modules in ",
            paths$mm_xlsx, " (stale module(s): ",
            paste(unique(c(stale$module, setdiff(module_auc$module, mm$module))),
                  collapse = ", "),
            "). Re-run 04_wgcna_", tissue, ".R.", call. = FALSE)
    return(NULL)
  }
  list(module_auc = module_auc, ora_all = ora_all)
}

inputs <- imap(config$tissues, load_tissue) |> compact()
if (length(inputs) == 0) stop("No tissue had usable inputs -- see warnings.")

# --- 2: Data prep ------------------------------------------------------------
prep_plot_df <- function(module_auc, ora_all) {
  top_bp <- ora_all |>
    group_by(module) |>
    arrange(p.adjust, pvalue, dplyr::desc(Count), .by_group = TRUE) |>
    slice_head(n = 1) |>
    ungroup() |>
    transmute(module, top_ID = ID, top_term = Description,
              top_padj = p.adjust, top_GeneRatio = GeneRatio)

  module_auc |>
    left_join(top_bp, by = "module") |>
    mutate(
      enriched = !is.na(top_padj) & top_padj < config$ora_padj,
      # capitalise first letter only (str_to_sentence would turn ATP -> Atp)
      term     = if_else(enriched,
                         paste0(toupper(substr(top_term, 1, 1)), substring(top_term, 2)),
                         paste0("No enriched term (", module, ")")),
      # y labels must be unique: add the module name to any repeated label
      term     = if_else(duplicated(term) | duplicated(term, fromLast = TRUE),
                         paste0(term, " (", module, ")"), term),
      label    = str_wrap(term, config$wrap_width),
      star     = if_else(sig, "*", ""),
      label    = factor(label, levels = label[order(auc)])   # highest AUC on top
    )
}

plot_dfs <- map(inputs, \(x) prep_plot_df(x$module_auc, x$ora_all))

# --- 3: Plot -----------------------------------------------------------------
build_auc_bar <- function(df) {
  n   <- nrow(df)
  pad <- 0.02
  ggplot(df, aes(y = label)) +
    geom_vline(xintercept = 0.5, linewidth = 0.4, colour = "grey40") +
    geom_rect(aes(xmin = 0.5, xmax = auc,
                  ymin = as.numeric(label) - 0.36, ymax = as.numeric(label) + 0.36,
                  fill = module),
              colour = "grey20", linewidth = 0.25) +
    geom_text(aes(x = if_else(auc >= 0.5, auc + pad, auc - pad),
                  hjust = if_else(auc >= 0.5, 0, 1),
                  label = paste0(sprintf("%.2f", auc), star)),
              size = config$value_size, fontface = "bold") +
    annotate("text", x = c(0.48, 0.52), y = n + 0.75,
             label = c("Lower in CRC", "Higher in CRC"),
             hjust = c(1, 0), size = config$value_size, colour = "grey30",
             fontface = "italic") +
    scale_fill_identity() +   # WGCNA colour names are R colours (same as fig_06)
    scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25),
                       expand = expansion(add = c(0.10, 0.10))) +
    scale_y_discrete(expand = expansion(add = c(0.6, 1.0))) +
    coord_cartesian(clip = "off") +
    labs(x = "Module AUC: CRC vs CTL", y = NULL) +
    theme_cr(base_size = config$base_size, title_hjust = 0) +
    theme(
      axis.text      = element_text(colour = "black"),
      axis.text.y    = element_text(lineheight = 0.9, size = config$base_size),
      axis.ticks.y   = element_blank(),
      axis.line.y    = element_blank(),
      plot.margin    = margin(4, 8, 2, 2)
    )
}

# --- 4: Save -----------------------------------------------------------------
iwalk(plot_dfs, \(df, tissue) {
  p     <- build_auc_bar(df)
  fig_h <- config$fig_h_base + config$fig_h_per_module * nrow(df)
  out   <- file.path(config$fig_dir, paste0(config$out_stem, "_", tissue))
  ggsave(paste0(out, ".pdf"), p, width = config$fig_w, height = fig_h,
         device = cairo_pdf)
  ggsave(paste0(out, ".png"), p, width = config$fig_w, height = fig_h,
         dpi = 300, bg = "white")
})

# --- 5: Excel export ---------------------------------------------------------
wb <- createWorkbook()
iwalk(plot_dfs, \(df, tissue) {
  sh <- paste0(str_to_title(tissue), "_module_auc")
  addWorksheet(wb, sh)
  writeData(wb, sh, df |>
              arrange(dplyr::desc(auc)) |>
              transmute(module, contrast = named_contrast, n_ctrl, n_case,
                        auc, ci_lo, ci_hi, p, fdr, sig,
                        top_GO_BP = top_term, top_ID, top_padj, top_GeneRatio,
                        shown_in_figure = enriched))
})
addWorksheet(wb, "README")
writeData(wb, "README", tibble(Note = c(
  "WGCNA module eigengene AUC, CRC (CRC_T1) vs CTL (CTL_T1); > 0.5 = higher in CRC. 95% DeLong CI.",
  "p = Wilcoxon rank-sum; fdr = BH across modules within contrast; * in figure = fdr < 0.05.",
  sprintf("top_GO_BP = lowest p.adjust GO:BP ORA term per module (ties: raw p, then Count); shown only if p.adjust < %.2f.",
          config$ora_padj),
  unlist(imap(config$tissues[names(plot_dfs)], \(p, t)
              sprintf("%s: AUC = %s; ORA = %s", t, p$auc_xlsx, p$ora_xlsx))),
  paste("Generated by fig_99_D_wgcna_module_auc.R on", Sys.Date())
)))
saveWorkbook(wb, file.path(config$data_dir, paste0(config$out_stem, ".xlsx")),
             overwrite = TRUE)

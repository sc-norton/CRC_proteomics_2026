# =============================================================================
# fig_99_L_robust_both_bars.R
# TAMM / OMRF 2026 conference slides -- companion bar chart to the robust NES
# scatter (fig_99_H): the pathways that are blood-robust in BOTH CRC vs CTL
# and CRC+RET vs CRC (the green "Both" points).
#
#   * one row per pathway, pathway name on the left (same short names as
#     fig_99_H), two bars per row: NES in CRC vs CTL and in CRC+RET vs CRC
#     (two greens, matching the scatter's "Both" colour)
#   * bar-end label = GSEA FDR (BH p.adjust) for that contrast, from the
#     ranking given by config$nes_ranking (blood_pct = the original GSEA)
#   * same selection as fig_99_H: concordance call "robust" in both
#     contrasts (FDR < 0.05, same NES sign, under the unadjusted AND the
#     blood_pct-adjusted ranking), after the representative_lookup
#     redundancy filter
#   * rows ordered by NES in CRC vs CTL (config$order_by)
# Outputs: fig_99_L_robust_both_bars.pdf/.png + xlsx.
# =============================================================================

# --- 0: Setup ----------------------------------------------------------------
# dplyr::select/count/desc/first are namespaced on purpose: Bioconductor
# packages loaded in the same session (S4Vectors, IRanges, AnnotationDbi) mask them.
setwd(rprojroot::find_rstudio_root_file())
if (!requireNamespace("pacman", quietly = TRUE)) install.packages("pacman")
pacman::p_load(dplyr, tidyr, tibble, stringr, purrr, ggplot2, scales, openxlsx)

# --- Configuration -----------------------------------------------------------
config <- list(
  robust_rds   = "99_sensitivity_analysis/c_data/blood_robust_contrasts/blood_robust_contrasts_muscle.rds",
  gsea_data    = "03_analysis/c_data/gsea_consolidated/gsea_pathway_data_consolidated.rds",
  theme_file   = "07_figures/a_scripts/00_theme.R",
  label_script = "07_figures/fig_05_reversal/a_scripts/fig_05_panel_B_pathway.R",
  fig_dir      = "07_figures/fig_99_TAMM_OMRF_2026/b_figures",
  data_dir     = "07_figures/fig_99_TAMM_OMRF_2026/c_data",
  out_stem     = "fig_99_L_robust_both_bars",
  gsea_group   = "SURV",
  tissue       = "Muscle",
  databases    = c("Hallmark", "GO:BP", "GO:MF", "KEGG", "Reactome"),
  use_redundancy_filter = TRUE,
  nes_ranking  = "blood_pct",      # "blood_pct" (= original GSEA) or "none"
  order_by     = "Cancer",         # "Cancer", "Training" or "mean"
  show_db      = TRUE,             # add the database in grey after the name
  fdr_style    = "threshold",            # "sci" (2e-7) or "threshold" (<0.001)
  wrap_width   = 30,
  fig_w        = 5.2,
  fig_h_base   = 0.9,
  fig_h_per_row = 0.36,
  base_size    = 9,
  fdr_size     = 2.5,
  show_title   = FALSE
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
CONTRAST_LABELS <- c(Cancer = "CRC vs CTL", Training = "CRC+RET vs CRC")
CONTRAST_FILLS  <- c(Cancer = colors$green_light, Training = colors$green_dark)

# same short names as fig_99_H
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

fix_label <- function(desc, db) {
  short <- if_else(db == "Hallmark", unname(pathway_label_map[desc]), NA_character_)
  x <- coalesce(short, unname(SHORT_LABELS[desc]), desc)
  x <- paste0(toupper(substr(x, 1, 1)), substring(x, 2))
  x |>
    str_replace_all("\\bmRNA\\b", "mRNA") |>
    str_replace_all("\\bAtp\\b", "ATP") |>
    str_replace_all("\\bDna\\b", "DNA")
}

fmt_fdr <- function(p) {
  if (config$fdr_style == "threshold") return(scales::label_pvalue(prefix = c("<", "", ">"))(p))
  if_else(p < 0.001,
          sprintf("%.0e", p) |> str_replace("e-0*", "e-"),
          sprintf("%.3f", p))
}

# --- 1: Load + select --------------------------------------------------------
if (!file.exists(config$robust_rds)) {
  stop("Robust GSEA results not found at ", config$robust_rds,
       " -- run 99_sensitivity_analysis/a_scripts/02_blood_robust_contrasts_muscle.R first.")
}
concord <- readRDS(config$robust_rds)$concordance
if (is.null(concord)) stop("No GSEA concordance in ", config$robust_rds, " (was run_gsea = FALSE?)")

nes_col  <- paste0("NES_", config$nes_ranking)
padj_col <- paste0("p.adjust_", config$nes_ranking)

wide <- concord |>
  filter(contrast %in% names(CONTRAST_LABELS), database %in% config$databases) |>
  transmute(contrast, database, ID, Description, call = pathway_call,
            NES = .data[[nes_col]], FDR = .data[[padj_col]]) |>
  pivot_wider(names_from = contrast, values_from = c(call, NES, FDR))

if (config$use_redundancy_filter) {
  rep_lookup <- readRDS(config$gsea_data)$representative_lookup |>
    filter(group == config$gsea_group, tissue == config$tissue) |>
    transmute(database = as.character(database), ID) |>
    distinct()
  wide <- wide |> semi_join(rep_lookup, by = c("database", "ID"))
}

both <- wide |>
  filter(call_Cancer == "robust", call_Training == "robust") |>
  dplyr::mutate(
    name  = fix_label(Description, database),
    name  = if (config$show_db) paste0(name, " <db>", database, "</db>") else name,
    sort_key = switch(config$order_by,
                      Cancer   = NES_Cancer,
                      Training = NES_Training,
                      mean     = (NES_Cancer + NES_Training) / 2))
if (nrow(both) == 0) stop("No pathways robust in both contrasts.")
message(sprintf("%d pathways robust in both contrasts", nrow(both)))

# wrap the name only (keep the database tag on the last line)
wrap_name <- function(x) {
  nm <- str_remove(x, " <db>.*$")
  db <- str_extract(x, "(?<=<db>).*(?=</db>)")
  paste0(str_wrap(nm, config$wrap_width), if_else(is.na(db), "", paste0("  (", db, ")")))
}

plot_df <- both |>
  dplyr::mutate(label = wrap_name(name)) |>
  arrange(sort_key) |>
  dplyr::mutate(label = factor(label, levels = unique(label))) |>
  dplyr::select(database, ID, Description, label, sort_key, starts_with("NES_"), starts_with("FDR_")) |>
  pivot_longer(c(starts_with("NES_"), starts_with("FDR_")),
               names_to = c(".value", "contrast"), names_sep = "_") |>
  dplyr::mutate(contrast  = factor(contrast, levels = rev(names(CONTRAST_LABELS))),
                fdr_lab   = fmt_fdr(FDR))

# --- 2: Plot -----------------------------------------------------------------
dodge  <- position_dodge(width = 0.8)
x_max  <- max(abs(plot_df$NES), na.rm = TRUE)
x_min  <- min(0, min(plot_df$NES, na.rm = TRUE))
pad    <- x_max * 0.02

p <- ggplot(plot_df, aes(x = NES, y = label, fill = contrast)) +
  geom_col(position = dodge, width = 0.78) +
  geom_vline(xintercept = 0, linewidth = 0.4) +
  geom_text(aes(x = if_else(NES >= 0, NES + pad, NES - pad),
                hjust = if_else(NES >= 0, 0, 1), label = fdr_lab),
            position = dodge, size = config$fdr_size, colour = colors$gray_dark) +
  scale_fill_manual(values = CONTRAST_FILLS, labels = CONTRAST_LABELS,
                    breaks = names(CONTRAST_LABELS), name = NULL) +
  scale_x_continuous(limits = c(x_min, x_max * 1.22), breaks = breaks_pretty(n = 4),
                     expand = expansion(mult = c(if (x_min < 0) 0.1 else 0, 0))) +
  labs(x = "NES", y = NULL,
       title    = if (config$show_title) "Robust in both contrasts" else NULL,
       subtitle = sprintf("Muscle | %d pathways robust in both | label = FDR", nrow(both))) +
  theme_cr(base_size = config$base_size, title_hjust = 0) +
  theme(
    axis.text       = element_text(colour = "black"),
    axis.text.y     = element_text(lineheight = 0.9, size = config$base_size),
    axis.ticks.y    = element_blank(),
    axis.line.y     = element_blank(),
    plot.subtitle   = element_text(colour = colors$gray_dark, face = "plain",
                                   size = config$base_size - 1, margin = margin(b = 4)),
    legend.position = "bottom",
    legend.margin   = margin(0, 0, 0, 0),
    legend.box.margin = margin(-4, 0, 0, 0),
    legend.text     = element_text(size = config$base_size - 1, face = "bold"),
    legend.key.size = unit(0.8, "lines"),
    plot.title.position = "plot",
    plot.margin     = margin(4, 6, 2, 2)
  )

fig_h <- config$fig_h_base + config$fig_h_per_row * nrow(both)
out <- file.path(config$fig_dir, config$out_stem)
ggsave(paste0(out, ".pdf"), p, width = config$fig_w, height = fig_h, device = cairo_pdf)
ggsave(paste0(out, ".png"), p, width = config$fig_w, height = fig_h, dpi = 300, bg = "white")

# --- 3: Excel export ---------------------------------------------------------
wb <- createWorkbook()
addWorksheet(wb, "pathways")
writeData(wb, "pathways", both |>
            arrange(dplyr::desc(sort_key)) |>
            transmute(database, ID, Description, label = fix_label(Description, database),
                      NES_CRCvCTL = NES_Cancer, FDR_CRCvCTL = FDR_Cancer,
                      NES_CRCRETvCRC = NES_Training, FDR_CRCRETvCRC = FDR_Training) |>
            left_join(concord |> filter(contrast == "Cancer") |>
                        dplyr::select(database, ID, FDR_CRCvCTL_none = p.adjust_none,
                                      FDR_CRCvCTL_blood = p.adjust_blood_pct),
                      by = c("database", "ID")) |>
            left_join(concord |> filter(contrast == "Training") |>
                        dplyr::select(database, ID, FDR_CRCRETvCRC_none = p.adjust_none,
                                      FDR_CRCRETvCRC_blood = p.adjust_blood_pct),
                      by = c("database", "ID")))
addWorksheet(wb, "README")
writeData(wb, "README", tibble(Note = c(
  "Pathways blood-robust in BOTH CRC vs CTL and CRC+RET vs CRC: GSEA p.adjust < 0.05, same NES sign, under both the blood_pct-adjusted and unadjusted limma rankings (02_blood_robust_contrasts_muscle.R) -- the green 'Both' points in fig_99_H.",
  sprintf("Plotted NES and FDR from the '%s' ranking; *_none / *_blood columns give both. Redundancy filter: %s.",
          config$nes_ranking, config$use_redundancy_filter),
  "Shared-group caveat: the two contrasts share CRC_T1 with opposite signs, which biases toward reversal; pathways moving the same way in both are therefore not an artefact of that bias.",
  paste("Generated by fig_99_L_robust_both_bars.R on", Sys.Date())
)))
saveWorkbook(wb, file.path(config$data_dir, paste0(config$out_stem, ".xlsx")), overwrite = TRUE)

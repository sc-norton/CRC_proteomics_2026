# =============================================================================
# fig_99_G_gsea_dotplot.R
# TAMM / OMRF 2026 conference slides -- GSEA dot plot, all 3 contrasts on x,
# top 20 pathways across contrasts on y (muscle by default).
#
# Same data and encodings as 07_figures/fig_04_gsea_dotplot (fig_04):
#   consolidated GSEA RDS, SURV group, redundancy-filter survivors only,
#   GO Slim excluded; fill = NES (blue-white-red, squished to +/-3),
#   size = -log10(adj. p) (0-15), black outline = significant in that
#   contrast, grey outline = not. Rows grouped by database.
#
# Pathway selection (config$rank_by) -- among pathways significant in at
# least one contrast:
#   "best"     -- rank by each pathway's lowest p.adjust across the three
#                 contrasts, keep top_n. NOTE: in muscle this is dominated by
#                 CRC+RET vs CTL (17 of 20 when written), because that
#                 contrast has the largest effects.
#   "balanced" -- take pathways round-robin from each contrast's own
#                 significance ranking (1st of each, 2nd of each, ...) until
#                 top_n unique pathways, so every contrast is represented.
#
# Hallmark names shortened with pathway_label_map from the fig_05 panel B
# script (EMT, OXPHOS, ...; Hallmark rows only); other names = Description_clean with acronym
# capitalisation fixed (Abc -> ABC, Atp -> ATP, ...).
# Outputs: fig_99_G_gsea_dotplot_<tissue>_<rank_by>.pdf/png + xlsx.
# =============================================================================

# --- 0: Setup ----------------------------------------------------------------
# dplyr::select/count/desc are namespaced on purpose: Bioconductor packages
# loaded in the same session (S4Vectors, IRanges, AnnotationDbi) mask them.
setwd(rprojroot::find_rstudio_root_file())
if (!requireNamespace("pacman", quietly = TRUE)) install.packages("pacman")
pacman::p_load(dplyr, tidyr, tibble, stringr, purrr, ggplot2, scales, openxlsx)

# --- Configuration -----------------------------------------------------------
config <- list(
  gsea_data    = "03_analysis/c_data/gsea_consolidated/gsea_pathway_data_consolidated.rds",
  theme_file   = "07_figures/a_scripts/00_theme.R",
  label_script = "07_figures/fig_05_reversal/a_scripts/fig_05_panel_B_pathway.R",
  fig_dir      = "07_figures/fig_99_TAMM_OMRF_2026/b_figures",
  data_dir     = "07_figures/fig_99_TAMM_OMRF_2026/c_data",
  out_stem     = "fig_99_G_gsea_dotplot",
  gsea_group   = "SURV",
  tissue       = "Muscle",
  top_n        = 20,
  rank_by      = c("best", "balanced"),   # one or both; each saved separately
  exclude_dbs  = "GO Slim",
  # Encodings (match fig_04)
  nes_limits   = c(-3, 3),
  size_limits  = c(0, 15),
  size_breaks  = c(5, 10, 15),
  # Sizing (inches; pt)
  fig_w        = 5.6,
  fig_h        = 6.8,
  base_size    = 9,
  wrap_width   = 34
)
dir.create(config$fig_dir,  showWarnings = FALSE, recursive = TRUE)
dir.create(config$data_dir, showWarnings = FALSE, recursive = TRUE)

source(config$theme_file)

COMPARISONS <- c("Cancer", "Residual", "Training")
COMP_LABELS <- c(Cancer   = "CRC\nvs CTL",
                 Residual = "CRC+RET\nvs CTL",
                 Training = "CRC+RET\nvs CRC")
DB_LEVELS   <- c("Hallmark", "GO:BP", "GO:CC", "GO:MF", "KEGG", "Reactome")

# pathway_label_map only (sourcing the whole fig_05 script would run its
# pacman call and need fig_05_style.R)
local({
  exprs  <- parse(config$label_script)
  is_map <- vapply(exprs, \(e) is.call(e) && identical(e[[1]], as.name("<-")) &&
                     identical(e[[2]], as.name("pathway_label_map")), logical(1))
  if (!any(is_map)) stop("pathway_label_map not found in ", config$label_script)
  eval(exprs[[which(is_map)[1]]], envir = globalenv())
})

fix_acronyms <- function(x) {
  x |>
    str_replace_all("\\bAbc\\b", "ABC") |>
    str_replace_all("\\bAtp\\b", "ATP") |>
    str_replace_all("\\bDna\\b", "DNA") |>
    str_replace_all("\\bRna\\b", "RNA") |>
    str_replace_all("\\bTrna\\b", "tRNA") |>
    str_replace_all("\\bMrna\\b", "mRNA") |>
    str_replace_all("\\bNadh\\b", "NADH")
}

# --- 1: Load data ------------------------------------------------------------
if (!file.exists(config$gsea_data)) {
  stop("Consolidated GSEA data not found at ", config$gsea_data,
       " -- run 02_gsea_pathway_consolidation.R first.")
}
gpd <- readRDS(config$gsea_data)

base <- gpd$gsea_supp_full |>
  filter(group == config$gsea_group, tissue == config$tissue,
         comparison %in% COMPARISONS, !database %in% config$exclude_dbs) |>
  mutate(database = as.character(database), comparison = as.character(comparison)) |>
  semi_join(gpd$representative_lookup |>
              filter(group == config$gsea_group) |>
              mutate(database = as.character(database)),
            by = c("tissue", "database", "ID"))

# --- 2: Pathway selection ----------------------------------------------------
select_pathways <- function(rank_by) {
  sig <- base |> filter(significant)
  if (rank_by == "best") {
    sig |>
      group_by(database, ID) |>
      summarise(min_padj = min(p.adjust), .groups = "drop") |>
      arrange(min_padj) |>
      slice_head(n = config$top_n) |>
      dplyr::select(database, ID)
  } else if (rank_by == "balanced") {
    # within-contrast rank, then interleave contrasts by rank
    sig |>
      group_by(comparison) |>
      arrange(p.adjust, .by_group = TRUE) |>
      mutate(rank_in = row_number()) |>
      ungroup() |>
      arrange(rank_in, match(comparison, COMPARISONS)) |>
      distinct(database, ID) |>
      slice_head(n = config$top_n)
  } else stop("rank_by must be 'best' or 'balanced'")
}

prep_plot_df <- function(keep) {
  base |>
    semi_join(keep, by = c("database", "ID")) |>
    mutate(
      # short names for Hallmark only (the map also holds title-case GO Slim
      # names that would otherwise leak into GO:BP rows)
      label      = if_else(database == "Hallmark",
                           coalesce(unname(pathway_label_map[Description]), Description_clean),
                           fix_acronyms(Description_clean)),
      comparison = factor(comparison, levels = COMPARISONS),
      database   = factor(database, levels = DB_LEVELS[DB_LEVELS %in% database]),
      # capped at the top of the size scale (works on any ggplot2 version)
      neglog10_p = pmin(-log10(pmax(p.adjust, 1e-300)), max(config$size_limits)),
      sig        = factor(significant, levels = c(TRUE, FALSE))
    ) |>
    group_by(database, ID) |>
    mutate(min_padj = min(p.adjust)) |>
    ungroup() |>
    # within each database block: most significant at the top
    arrange(database, min_padj) |>
    mutate(label = factor(label, levels = rev(unique(label))))
}

# --- 3: Plot -----------------------------------------------------------------
build_dotplot <- function(df) {
  ggplot(df, aes(x = comparison, y = label)) +
    geom_point(aes(fill = NES, size = neglog10_p, colour = sig),
               shape = 21, stroke = 0.6) +
    scale_fill_gradient2(low = colors$blue, mid = "white", high = colors$red,
                         midpoint = 0, limits = config$nes_limits,
                         oob = squish, name = "NES") +
    scale_size_continuous(range = c(0.5, 6.5), limits = config$size_limits,
                          breaks = config$size_breaks,
                          name = expression(-log[10]*"(adj. "*italic(p)*")")) +
    scale_colour_manual(values = c(`TRUE` = "black", `FALSE` = "grey75"), guide = "none") +
    scale_x_discrete(labels = COMP_LABELS, position = "top") +
    scale_y_discrete(labels = \(x) str_wrap(x, config$wrap_width)) +
    facet_grid(rows = vars(database), scales = "free_y", space = "free_y",
               switch = "y") +
    guides(fill = guide_colourbar(order = 1, barheight = unit(0.6, "lines"),
                                  barwidth = unit(5, "lines"), title.vjust = 0.8),
           size = guide_legend(order = 2, nrow = 1, title.vjust = 0.6)) +
    labs(x = NULL, y = NULL) +
    theme_cr(base_size = config$base_size) +
    theme(
      axis.text.x        = element_text(colour = "black", lineheight = 0.9, size = config$base_size),
      axis.text.y        = element_text(colour = "black", lineheight = 0.85,
                                        size = config$base_size - 1),
      axis.ticks         = element_blank(),
      axis.line          = element_blank(),
      panel.border       = element_rect(colour = "grey40", fill = NA, linewidth = 0.4),
      panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.3),
      panel.spacing      = unit(0.25, "lines"),
      strip.placement    = "outside",
      strip.background   = element_rect(fill = "grey92", colour = NA),
      strip.text.y.left  = element_text(angle = 0, hjust = 0, size = config$base_size - 1,
                                        margin = margin(l = 3, r = 3)),
      legend.position    = "bottom",
      legend.box         = "vertical",
      legend.box.just    = "left",
      legend.spacing.y   = unit(0, "pt"),
      legend.title       = element_text(size = config$base_size - 1),
      legend.text        = element_text(size = config$base_size - 2),
      legend.margin      = margin(0, 0, 0, 0),
      legend.spacing.x   = unit(3, "pt"),
      plot.margin        = margin(2, 6, 2, 2)
    )
}

# --- 4: Build + save ---------------------------------------------------------
results <- map(set_names(config$rank_by), \(rb) {
  df <- prep_plot_df(select_pathways(rb))
  p  <- build_dotplot(df)
  out <- file.path(config$fig_dir,
                   paste0(config$out_stem, "_", tolower(config$tissue), "_", rb))
  ggsave(paste0(out, ".pdf"), p, width = config$fig_w, height = config$fig_h,
         device = cairo_pdf)
  ggsave(paste0(out, ".png"), p, width = config$fig_w, height = config$fig_h,
         dpi = 300, bg = "white")
  df
})

# --- 5: Excel export ---------------------------------------------------------
wb <- createWorkbook()
iwalk(results, \(df, rb) {
  addWorksheet(wb, rb)
  writeData(wb, rb, df |>
              arrange(database, min_padj, comparison) |>
              transmute(database = as.character(database), ID, label = as.character(label),
                        Description = Description_clean, comparison = as.character(comparison),
                        NES, p.adjust, significant, setSize))
})
addWorksheet(wb, "README")
writeData(wb, "README", tibble(Note = c(
  sprintf("%s GSEA, %s group; redundancy-filter survivors; databases excluded: %s.",
          config$tissue, config$gsea_group, paste(config$exclude_dbs, collapse = ", ")),
  "best = top pathways by lowest p.adjust across the 3 contrasts; balanced = round-robin from each contrast's own ranking.",
  "Cancer = CRC vs CTL; Residual = CRC+RET vs CTL; Training = CRC+RET vs CRC.",
  paste("Generated by fig_99_G_gsea_dotplot.R on", Sys.Date())
)))
saveWorkbook(wb, file.path(config$data_dir, paste0(config$out_stem, "_", tolower(config$tissue), ".xlsx")),
             overwrite = TRUE)

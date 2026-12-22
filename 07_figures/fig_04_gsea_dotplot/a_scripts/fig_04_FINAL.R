# =============================================================================
# fig_04_FINAL.R
# Figure 4 -- pathway enrichment (GSEA)
#
#   A  Muscle: top 10 pathways by FDR in each contrast (all databases)
#   B  Plasma: same (only pathways with FDR < 0.05 are shown; plasma has few)
#
# Pathways significant in both CRC vs CTL and CRC+RET vs CRC (NES comparison,
# leading-edge overlap) moved to a supplement; all of them appear in the
# Fig 5 NES scatter.
#
# Pathways: the redundancy-filtered representatives from the consolidation
# script (representative_lookup), as in Fig 2C, so near-duplicate terms from
# different databases are not listed twice.
#
# Input : 04_pathway_analysis/c_data/gsea_consolidated/gsea_pathway_data_consolidated.rds
#         (04_pathway_analysis/a_scripts/02_gsea_pathway_consolidation_FINAL.R)
#         07_figures/fig_05_reversal/a_scripts/fig_05_panel_B_pathway.R
#         (pathway_label_map: short Hallmark names, as fig_99)
# Output: 07_figures/fig_04_gsea_dotplot/b_figures/fig_04.pdf/.png
#         07_figures/fig_04_gsea_dotplot/c_data/fig_04_data.xlsx
#
# Uses the shared publication layer in 00_theme.R (built at print size).
# =============================================================================

setwd(rprojroot::find_rstudio_root_file())
if (!requireNamespace("pacman", quietly = TRUE)) install.packages("pacman")
pacman::p_load(readxl, dplyr, tidyr, tibble, stringr, purrr, ggplot2, ggtext, patchwork, cowplot, writexl)

source("07_figures/a_scripts/00_theme.R")   # colors, theme_fig(), fig_with_title(), fig_save()

# --- 0: Configuration ----------------------------------------------------------
config <- list(
  gsea_data    = "04_pathway_analysis/c_data/gsea_consolidated/gsea_pathway_data_consolidated.rds",
  label_script = "07_figures/fig_05_reversal/a_scripts/fig_05_panel_B_pathway.R",
  fig_dir      = "07_figures/fig_04_gsea_dotplot/b_figures",
  data_dir     = "07_figures/fig_04_gsea_dotplot/c_data",
  gsea_group   = "SURV",
  fdr          = 0.05
)
dir.create(config$fig_dir,  recursive = TRUE, showWarnings = FALSE)
dir.create(config$data_dir, recursive = TRUE, showWarnings = FALSE)

CONTRASTS <- c(Cancer = "CRC vs CTL", Residual = "CRC+RET vs CTL", Training = "CRC+RET vs CRC")
N_TOP     <- 10                             # panels A/B: pathways per contrast
DB_SHORT  <- c(`GO:BP` = "BP", `GO:CC` = "CC", `GO:MF` = "MF", `GO Slim` = "Slim",
               KEGG = "KEGG", Reactome = "React.", Hallmark = "HM")
DIR_COLS  <- c(Up = colors$red, Down = colors$blue)
WRAP      <- 34                             # characters per pathway-name line

# short names: Hallmark map from the fig_05 panel B script, plus a few long terms
local({
  exprs  <- parse(config$label_script)
  is_map <- vapply(exprs, function(e) is.call(e) && identical(e[[1]], as.name("<-")) &&
                     identical(e[[2]], as.name("pathway_label_map")), logical(1))
  eval(exprs[[which(is_map)[1]]], envir = globalenv())
})
SHORT_LABELS <- c(
  "Regulation of Insulin-like Growth Factor (IGF) transport and uptake by Insulin-like Growth Factor Binding Proteins (IGFBPs)" = "IGF transport & uptake by IGFBPs",
  "Platelet activation, signaling and aggregation" = "Platelet activation",
  "Response to elevated platelet cytosolic Ca2+" = "Platelet Ca2+ response",
  "Metal ion transmembrane transporter activity" = "Metal ion transporter activity",
  "metal ion transmembrane transporter activity" = "Metal ion transporter activity",
  "Activation of the mRNA upon binding of the cap-binding complex and eIFs, and subsequent binding to 43S" = "mRNA activation for translation",
  "Pathways of neurodegeneration - multiple diseases" = "Neurodegeneration pathways"
)
fix_label <- function(desc, db) {
  short <- ifelse(db == "Hallmark", unname(pathway_label_map[desc]), NA_character_)
  x <- coalesce(short, unname(SHORT_LABELS[desc]), desc)
  x <- paste0(toupper(substr(x, 1, 1)), substring(x, 2))
  x %>% str_replace_all("\\bAbc\\b", "ABC") %>% str_replace_all("\\bAtp\\b", "ATP") %>%
    str_replace_all("\\bDna\\b", "DNA") %>% str_replace_all("\\bRna\\b", "RNA") %>%
    str_replace_all("\\bmrna\\b|\\bMrna\\b", "mRNA") %>% str_replace_all("\\bTca\\b", "TCA")
}
fmt_fdr <- function(p) ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))

# --- 1: Data prep ----------------------------------------------------------------
g   <- readRDS(config$gsea_data)
rep <- g$representative_lookup %>% filter(group == config$gsea_group) %>%
  transmute(tissue = as.character(tissue), database = as.character(database), ID) %>% distinct()
gsea <- g$gsea_supp_full %>%
  filter(group == config$gsea_group, comparison %in% names(CONTRASTS)) %>%
  mutate(tissue = as.character(tissue), database = as.character(database),
         comparison = as.character(comparison)) %>%
  semi_join(rep, by = c("tissue", "database", "ID")) %>%
  mutate(label = fix_label(Description, database),
         direction = ifelse(NES > 0, "Up", "Down"))

# A/B: top N per tissue x contrast among FDR < 0.05
top_tbl <- gsea %>%
  filter(p.adjust < config$fdr) %>%
  group_by(tissue, comparison) %>%
  slice_min(p.adjust, n = N_TOP, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(contrast = factor(CONTRASTS[comparison], levels = CONTRASTS))
n_sig <- gsea %>% group_by(tissue, comparison) %>%
  summarise(n_sig = sum(p.adjust < config$fdr), n_tested = n(), .groups = "drop")

# --- 2: Panel builders -------------------------------------------------------------
label_md <- function(label, db) {
  paste0(str_replace_all(str_wrap(label, WRAP), "\n", "<br>"),
         " <span style='color:#7A7A7A;font-size:5pt'>", DB_SHORT[db], "</span>")
}

panel_top <- function(tis) {
  df <- top_tbl %>% filter(tissue == tis) %>%
    mutate(y = label_md(label, database)) %>%
    group_by(contrast) %>% arrange(p.adjust, .by_group = TRUE) %>%
    mutate(y = factor(paste(contrast, y, sep = "||"),
                      levels = rev(unique(paste(contrast, y, sep = "||"))))) %>% ungroup()
  lim <- max(abs(df$NES)) * 1.9
  empty <- n_sig %>% filter(tissue == tis, n_sig == 0) %>%
    mutate(contrast = factor(CONTRASTS[comparison], levels = CONTRASTS))
  ggplot(df, aes(NES, y, fill = direction)) +
    geom_col(width = 0.72) +
    geom_vline(xintercept = 0, linewidth = FIG_PUB$line) +
    geom_text(aes(x = ifelse(NES > 0, NES + lim * 0.02, NES - lim * 0.02),
                  hjust = ifelse(NES > 0, 0, 1), label = fmt_fdr(p.adjust)),
              size = fig_pt(5), colour = colors$gray_dark) +
    { if (nrow(empty) > 0)
        geom_text(data = empty, aes(x = 0, y = 1, label = "No pathways at FDR < 0.05"),
                  inherit.aes = FALSE, size = fig_pt(FIG_PUB$small_size), fontface = "italic",
                  colour = colors$gray_dark) } +
    scale_fill_manual(values = DIR_COLS, name = NULL) +
    scale_y_discrete(labels = function(x) sub("^.*\\|\\|", "", x)) +
    scale_x_continuous(limits = c(-lim, lim), breaks = scales::breaks_pretty(3)) +
    facet_wrap(~ contrast, nrow = 1, scales = "free_y", drop = FALSE) +
    coord_cartesian(clip = "off") +
    labs(x = "NES", y = NULL) +
    theme_fig() +
    theme(axis.text.y = element_markdown(size = 5.5, lineheight = 1.0),
          axis.ticks.y = element_blank(), panel.spacing.x = unit(6, "pt"),
          legend.position = "none")
}

# --- 3: Assemble -------------------------------------------------------------------
W <- FIG_PUB$width
rows_m <- max(table(top_tbl$tissue[top_tbl$tissue == "Muscle"], top_tbl$comparison[top_tbl$tissue == "Muscle"]))
rows_p <- max(c(1, table(top_tbl$tissue[top_tbl$tissue == "Plasma"], top_tbl$comparison[top_tbl$tissue == "Plasma"])))
row_h  <- 0.2                                    # in per pathway row (2-line names)
h_A <- FIG_PUB$strip_h + 0.55 + rows_m * row_h
h_B <- FIG_PUB$strip_h + 0.55 + rows_p * row_h

A <- fig_with_title(panel_top("Muscle"), "A", "Muscle: top 10 pathways per contrast",
                    sprintf("Top %d by FDR (all databases, non-redundant); bar = NES (red up, blue down); label = FDR", N_TOP),
                    W, h_A)
B <- fig_with_title(panel_top("Plasma"), "B", "Plasma: top pathways per contrast",
                    "All pathways at FDR < 0.05", W, h_B)
fig_04 <- plot_grid(A, B, ncol = 1, rel_heights = c(h_A, h_B))
fig_h <- h_A + h_B
fig_save(fig_04, file.path(config$fig_dir, "fig_04"), W, fig_h)
message(sprintf("Fig 4: %.2f x %.2f in", W, fig_h))

# --- 4: Companion workbook ------------------------------------------------------------
write_xlsx(list(
  README = tibble(Note = c(
    sprintf("GSEA (group %s) from the consolidated GSEA data; pathways restricted to the redundancy-filtered representatives (representative_lookup), as in Fig 2C.", config$gsea_group),
    sprintf("Panels_A_B_top: top %d pathways by FDR (p.adjust < %.2f) per tissue x contrast, all databases. Significance_counts: pathways tested / significant.", N_TOP, config$fdr),
    paste("Generated by fig_04_FINAL.R on", Sys.Date()))),
  Significance_counts = n_sig %>% mutate(contrast = CONTRASTS[comparison]),
  Panels_A_B_top      = top_tbl %>% transmute(tissue, contrast = as.character(contrast), database, ID,
                                              Description, label, NES, pvalue, p.adjust, setSize)
), file.path(config$data_dir, "fig_04_data.xlsx"))

message("Done. Figure 4 written to ", file.path(config$fig_dir, "fig_04.pdf"))

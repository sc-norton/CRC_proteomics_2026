# =============================================================================
# fig_10_heatmap.R
# Figure 10 -- logFC heatmap of every skeletal muscle protein across the three
# contrasts (Cancer = CRC vs CTL, Residual = CRC+RET vs CTL, Training =
# CRC+RET vs CRC), with significance marked.
#
# Two outputs, same row order:
#   fig_10           One page, all 1,958 proteins (too many rows for labels).
#                    Next to each contrast's logFC column, a narrow strip
#                    marks the strictest threshold that protein passes.
#   fig_10_supp      Multi-page, every protein with p < 0.05 in at least one
#                    contrast: gene names and stars readable in each cell.
#
# Significance (strictest threshold passed, in that contrast):
#   ***  FDR < 0.05     **  Pi < 0.05     *  p < 0.05
# The thresholds are not nested (Pi = p^|logFC| can pass with p >= 0.05 when
# |logFC| > 1), so each cell shows only the strictest one it passes -- the
# same tiers as Figure 2B.
#
# Row order: hierarchical clustering (Ward.D2, Euclidean) on the three logFCs
# of all proteins, so proteins with similar patterns across contrasts sit
# together. The supplement keeps that order (a subset of the same rows).
#
# Colour scale: blue (down) - white - red (up), symmetric, capped at the 99th
# percentile of |logFC| so a few extreme proteins don't wash out the rest
# (values beyond the cap are drawn at the end colour).
#
# Input : 03_differential_abundance/c_data/muscle/limma_results_all_muscle_cv.xlsx
#         (blood_pct-adjusted model, as in the main figures)
# Output: 07_figures/fig_10_heatmap/b_figures/fig_10.pdf/.png
#         07_figures/fig_10_heatmap/b_figures/fig_10_supp.pdf  (multi-page)
#         07_figures/fig_10_heatmap/c_data/fig_10_data.xlsx
# =============================================================================

# --- 0: Setup ------------------------------------------------------------------
setwd(rprojroot::find_rstudio_root_file())
if (!requireNamespace("pacman", quietly = TRUE)) install.packages("pacman")
pacman::p_load(readxl, dplyr, tidyr, purrr, tibble, stringr, ggplot2, cowplot, scales, writexl)

source("07_figures/a_scripts/00_theme.R")   # colors, FIG_PUB, theme_fig(), fig_title_strip(), fig_save()

config <- list(
  limma_xlsx = "03_differential_abundance/c_data/muscle/limma_results_all_muscle_cv.xlsx",
  fig_dir    = "07_figures/fig_10_heatmap/b_figures",
  data_dir   = "07_figures/fig_10_heatmap/c_data",
  sig        = 0.05,
  cap_q      = 0.99,          # colour scale capped at this quantile of |logFC|
  hclust     = "ward.D2"
)
dir.create(config$fig_dir,  recursive = TRUE, showWarnings = FALSE)
dir.create(config$data_dir, recursive = TRUE, showWarnings = FALSE)

CONTRASTS <- c(Cancer = "CRC vs CTL", Residual = "CRC+RET vs CTL", Training = "CRC+RET vs CRC")
TIERS     <- c("FDR < 0.05", "\u03a0 < 0.05", "p < 0.05")            # strictest -> least strict
STARS     <- setNames(c("***", "**", "*"), TIERS)
TIER_COLS <- setNames(c("grey15", "grey50", "grey80"), TIERS)        # overview strips

COL_LOW  <- colors$blue
COL_HIGH <- colors$red

# Print sizing (inches / pt)
F10 <- list(
  # overview (all proteins)
  ov_width   = 3.5,    # in -- 89 mm, single column
  ov_height  = 8.5,    # in
  heat_w     = 1,      # relative width of a logFC column
  strip_w    = 0.22,   # relative width of the significance strip beside it
  gap_w      = 0.18,   # space between contrasts
  # supplement (significant proteins, readable)
  sp_width   = FIG_PUB$width,   # in -- 178 mm
  sp_height  = 9.5,    # in
  row_h      = 0.085,  # in -- one protein row (fits 5.5 pt text)
  blocks     = 2,      # protein columns side by side per page
  gene_pt    = 5.5,    # pt -- gene labels
  star_pt    = 6,      # pt -- stars
  strip_h    = FIG_PUB$strip_h2
)

# --- 1: Data ---------------------------------------------------------------------
limma <- imap_dfr(CONTRASTS, function(lab, ctr) {
  read_excel(config$limma_xlsx, sheet = ctr) %>%
    transmute(uniprot, gene, contrast = ctr, logFC, P.Value, Pi.Val, adj.P.Val)
})

long <- limma %>%
  mutate(tier = case_when(adj.P.Val < config$sig ~ TIERS[1],
                          Pi.Val    < config$sig ~ TIERS[2],
                          P.Value   < config$sig ~ TIERS[3]),
         stars = coalesce(unname(STARS[tier]), ""),
         contrast = factor(contrast, levels = names(CONTRASTS)))

# display label: gene symbol (UniProt if missing); disambiguate repeated symbols
labels <- long %>% distinct(uniprot, gene) %>%
  mutate(label = coalesce(na_if(gene, ""), uniprot)) %>%
  group_by(label) %>% mutate(label = if (n() > 1) paste0(label, " (", uniprot, ")") else label) %>%
  ungroup()
long <- long %>% left_join(labels %>% dplyr::select(uniprot, label), by = "uniprot")

# --- 2: Row order (clustering on the three logFCs) ---------------------------------
wide <- long %>% dplyr::select(uniprot, contrast, logFC) %>%
  pivot_wider(names_from = contrast, values_from = logFC)
mat <- as.matrix(wide[, names(CONTRASTS)]); rownames(mat) <- wide$uniprot
if (anyNA(mat)) stop("Missing logFC values -- every protein needs all three contrasts.")
hc <- hclust(dist(mat), method = config$hclust)
row_order <- rownames(mat)[hc$order]
long <- long %>% mutate(row = match(uniprot, row_order))   # 1 = top

n_prot <- length(row_order)
sig_any <- long %>% group_by(uniprot) %>% summarise(any_sig = any(!is.na(tier)), .groups = "drop")
message(sprintf("Fig 10: %d proteins; %d significant (p < %.2f) in at least one contrast",
                n_prot, sum(sig_any$any_sig), config$sig))
print(long %>% count(contrast, tier) %>% pivot_wider(names_from = tier, values_from = n))

# --- 3: Shared colour scale ----------------------------------------------------------
cap <- ceiling(quantile(abs(long$logFC), config$cap_q, na.rm = TRUE) * 10) / 10
fill_scale <- function(guide = "colourbar")
  scale_fill_gradient2(low = COL_LOW, mid = "white", high = COL_HIGH, midpoint = 0,
                       limits = c(-cap, cap), oob = squish, breaks = pretty_breaks(4)(c(-cap, cap)),
                       name = expression(log[2]*FC), guide = guide)
# fill colour of a cell (for choosing white / black stars)
fill_col <- function(v) {
  pal <- gradient_n_pal(c(COL_LOW, "white", COL_HIGH), values = c(0, 0.5, 1))
  pal(rescale(pmin(pmax(v, -cap), cap), from = c(-cap, cap)))
}
is_dark <- function(cols) colSums(col2rgb(cols) * c(0.299, 0.587, 0.114)) / 255 < 0.5

# x layout: for each contrast, [logFC column][significance strip][gap]
x_layout <- tibble(contrast = factor(names(CONTRASTS), levels = names(CONTRASTS))) %>%
  mutate(i = as.integer(contrast) - 1,
         left    = i * (F10$heat_w + F10$strip_w + F10$gap_w),
         heat_x  = left + F10$heat_w / 2,
         strip_x = left + F10$heat_w + F10$strip_w / 2)

# --- 4: Overview -- all proteins --------------------------------------------------------
build_overview <- function() {
  d  <- long %>% left_join(x_layout, by = "contrast")
  st <- d %>% filter(!is.na(tier)) %>% mutate(col = unname(TIER_COLS[tier]))
  x_max <- max(x_layout$left) + F10$heat_w + F10$strip_w
  ggplot(d) +
    geom_tile(aes(x = heat_x, y = row, fill = logFC), width = F10$heat_w, height = 1) +
    # significance strips: fixed colours, one per tier (not a second fill scale)
    annotate("rect", xmin = x_layout$strip_x - F10$strip_w / 2, xmax = x_layout$strip_x + F10$strip_w / 2,
             ymin = 0.5, ymax = n_prot + 0.5, fill = "grey97", colour = NA) +
    geom_tile(data = st, aes(x = strip_x, y = row), width = F10$strip_w, height = 1,
              fill = st$col, colour = NA) +
    fill_scale(guide = guide_colourbar(direction = "horizontal", title.position = "top",
                                       barwidth = unit(1.1, "in"), barheight = unit(0.08, "in"))) +
    scale_x_continuous(breaks = x_layout$heat_x, labels = unname(CONTRASTS),
                       limits = c(0, x_max), expand = c(0, 0), position = "top") +
    scale_y_reverse(expand = c(0, 0)) +
    labs(x = NULL, y = sprintf("%s proteins (clustered by logFC)", comma(n_prot))) +
    theme_fig() +
    theme(axis.text.x  = element_text(face = "bold", colour = "black", size = FIG_PUB$small_size),
          axis.text.y  = element_blank(), axis.ticks = element_blank(), axis.line = element_blank(),
          axis.title.y = element_text(size = FIG_PUB$small_size, colour = colors$gray_dark),
          panel.grid   = element_blank(),
          legend.position = "bottom",
          legend.title = element_text(size = FIG_PUB$small_size, face = "bold", hjust = 0.5),
          legend.text  = element_text(size = FIG_PUB$small_size),
          legend.margin = margin(0, 0, 0, 0),
          plot.margin  = margin(2, 4, 2, 2))
}

# key for the significance strips (and the stars used in the supplement)
tier_key <- function(show_stars = FALSE) {
  k <- tibble(tier = factor(TIERS, levels = TIERS), x = seq_along(TIERS) * 1.15,
              lab = if (show_stars) paste(STARS, TIERS) else TIERS)
  ggplot(k) +
    { if (!show_stars) geom_point(aes(x = x, y = 1), shape = 22, size = 2.4, stroke = 0,
                                  fill = unname(TIER_COLS[TIERS])) } +
    geom_text(aes(x = x + if (show_stars) 0 else 0.08, y = 1, label = lab),
              hjust = if (show_stars) 0.5 else 0, size = fig_pt(FIG_PUB$small_size), fontface = "bold") +
    scale_x_continuous(limits = c(0.7, max(k$x) + 1), expand = c(0, 0)) +
    theme_void()
}

p_over <- build_overview()
ov_body <- plot_grid(p_over, tier_key(), ncol = 1, rel_heights = c(F10$ov_height - FIG_PUB$strip_h - 0.25, 0.25))
ov_title <- fig_title_strip(fig_panel_left_in(p_over), NA, "Muscle proteome: logFC by contrast",
                            "All quantified proteins; strip beside each column = strictest threshold passed",
                            width_in = F10$ov_width, height_in = FIG_PUB$strip_h)
fig_10 <- plot_grid(ov_title, ov_body, ncol = 1,
                    rel_heights = c(FIG_PUB$strip_h, F10$ov_height - FIG_PUB$strip_h))
fig_save(fig_10, file.path(config$fig_dir, "fig_10"), F10$ov_width, F10$ov_height)

# --- 5: Supplement -- significant proteins, readable ---------------------------------------
sig_ids  <- sig_any$uniprot[sig_any$any_sig]
sp <- long %>% filter(uniprot %in% sig_ids) %>%
  mutate(srow = dense_rank(row))                              # keeps the clustered order
n_sig <- n_distinct(sp$uniprot)

legend_h <- 0.45
body_h   <- F10$sp_height - F10$strip_h - legend_h
per_block <- floor((body_h - 0.35) / F10$row_h)               # 0.35 in: column headers + margins
per_page  <- per_block * F10$blocks
n_pages   <- ceiling(n_sig / per_page)
message(sprintf("Supplement: %d proteins, %d rows per column, %d per page, %d page(s)",
                n_sig, per_block, per_page, n_pages))

build_block <- function(d, n_rows) {
  d <- d %>% mutate(r = srow - min(srow) + 1, fill = fill_col(logFC),
                    star_col = if_else(is_dark(fill), "white", "black"))
  lab <- d %>% distinct(r, label)
  ggplot(d, aes(x = contrast, y = r)) +
    geom_tile(aes(fill = logFC), colour = "white", linewidth = 0.2) +
    geom_text(aes(label = stars, colour = star_col), size = fig_pt(F10$star_pt), vjust = 0.75) +
    scale_colour_identity() +
    fill_scale(guide = "none") +
    scale_x_discrete(labels = unname(CONTRASTS), position = "top", expand = c(0, 0)) +
    scale_y_reverse(breaks = lab$r, labels = lab$label, limits = c(n_rows + 0.5, 0.5), expand = c(0, 0)) +
    labs(x = NULL, y = NULL) +
    theme_fig() +
    theme(axis.text.x = element_text(face = "bold", colour = "black", size = FIG_PUB$small_size),
          axis.text.y = element_text(face = "italic", colour = "black", size = F10$gene_pt),
          axis.ticks = element_blank(), axis.line = element_blank(), panel.grid = element_blank(),
          plot.margin = margin(2, 8, 2, 2))
}

sp_legend <- get_legend(
  ggplot(tibble(x = 1, y = 1, v = 0), aes(x, y, fill = v)) + geom_tile() +
    fill_scale(guide = guide_colourbar(direction = "horizontal", title.position = "left",
                                       title.vjust = 0.8, barwidth = unit(1.3, "in"),
                                       barheight = unit(0.08, "in"))) +
    theme(legend.title = element_text(size = FIG_PUB$small_size, face = "bold"),
          legend.text  = element_text(size = FIG_PUB$small_size)))
sp_key <- plot_grid(sp_legend, tier_key(show_stars = TRUE), nrow = 1, rel_widths = c(1, 1.2))

pages <- map(seq_len(n_pages), function(pg) {
  rows_pg <- ((pg - 1) * per_page + 1):min(pg * per_page, n_sig)
  blocks <- split(rows_pg, ceiling(seq_along(rows_pg) / per_block))
  plots  <- map(blocks, ~ build_block(filter(sp, srow %in% .x), per_block))
  while (length(plots) < F10$blocks) plots <- c(plots, list(NULL))   # last page: empty slot
  body <- plot_grid(plotlist = plots, nrow = 1)
  title <- fig_title_strip(fig_panel_left_in(plots[[1]]), NA,
                           sprintf("Muscle proteins with p < 0.05 in any contrast%s",
                                   if (n_pages > 1) sprintf(" (%d of %d)", pg, n_pages) else ""),
                           sprintf("%d proteins, clustered by logFC (same order as Figure 10); *** FDR, ** \u03a0, * p < 0.05 (strictest threshold passed)", n_sig),
                           width_in = F10$sp_width, height_in = F10$strip_h)
  plot_grid(title, body, sp_key, ncol = 1, rel_heights = c(F10$strip_h, body_h, legend_h))
})

sp_pdf <- file.path(config$fig_dir, "fig_10_supp.pdf")
cairo_pdf(sp_pdf, width = F10$sp_width, height = F10$sp_height, onefile = TRUE)
walk(pages, print)
invisible(dev.off())
iwalk(pages, function(p, i)
  ggsave(file.path(config$fig_dir, sprintf("fig_10_supp_p%d.png", i)), p,
         width = F10$sp_width, height = F10$sp_height, units = "in", dpi = 300, bg = "white"))

# --- 6: Companion workbook ----------------------------------------------------------------
to_wide <- function(d) d %>%
  dplyr::select(row, uniprot, gene, label, contrast, logFC, P.Value, Pi.Val, adj.P.Val, stars) %>%
  pivot_wider(names_from = contrast, values_from = c(logFC, P.Value, Pi.Val, adj.P.Val, stars),
              names_glue = "{contrast}_{.value}") %>%
  arrange(row) %>% rename(figure_row = row)
write_xlsx(list(
  README = tibble(Note = c(
    "Figure 10: logFC of every muscle protein in the three contrasts (Cancer = CRC vs CTL, Residual = CRC+RET vs CTL, Training = CRC+RET vs CRC); blood_pct-adjusted limma model.",
    sprintf("Rows in figure order: hierarchical clustering (%s, Euclidean) on the three logFCs. figure_row = position in Figure 10 (1 = top).", config$hclust),
    "stars = strictest threshold passed in that contrast: *** FDR < 0.05, ** Pi < 0.05, * p < 0.05 (not nested: Pi can pass with p >= 0.05 when |logFC| > 1).",
    sprintf("Colour scale capped at +/- %.1f (the %.0fth percentile of |logFC|); larger values are drawn at the end colour.", cap, 100 * config$cap_q),
    "Supplement_Proteins: the proteins in fig_10_supp (p < 0.05 in at least one contrast), same order.",
    paste("Generated by fig_10_heatmap.R on", Sys.Date()))),
  All_Proteins        = to_wide(long),
  Supplement_Proteins = to_wide(filter(long, uniprot %in% sig_ids))
), file.path(config$data_dir, "fig_10_data.xlsx"))

message("Done. Figure 10: ", file.path(config$fig_dir, "fig_10.pdf"), "; supplement: ", sp_pdf)

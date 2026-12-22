# =============================================================================
# fig_06_FINAL.R
# Figure 6 -- WGCNA co-expression modules (blood-adjusted network)
#
#   A  Module size (proteins per module)
#   B  Eigengene trajectory: mean +/- SE for CTL, CRC, CRC+RET; brackets for
#      eigengene contrasts with FDR < 0.05 (05_wgcna mixed-model contrasts,
#      BH across modules within contrast)
#   C  Top non-redundant GO terms per module (05_wgcna ORA, FDR < 0.05)
#   D  Hub proteins per module (highest kME in own module)
#
# One row per module (largest first), shared across all four panels.
# Built at PRINTED size (7 in / 178 mm wide): every size below is the size
# that appears in the journal (axis text 7 pt, labels 6 pt, titles 9 pt).
#
# Input : 05_wgcna/c_data/<tissue>/report_data_<tissue>.rds
#         (written by 05_wgcna/a_scripts/<tissue>/01_wgcna_<tissue>.R)
# Output: 07_figures/fig_06_wgcna/b_figures/fig_06_wgcna_<tissue>.pdf/.png
#         07_figures/fig_06_wgcna/c_data/fig_06_wgcna_<tissue>_data.xlsx
#
# Replaces fig_06_module_summary.R + fig_06_composite.R, which read the old
# (unadjusted) WGCNA bundle and re-ran a multi-database ORA. This script uses
# the GO ORA already run by the WGCNA script, so no clusterProfiler needed.
# =============================================================================

setwd(rprojroot::find_rstudio_root_file())
if (!requireNamespace("pacman", quietly = TRUE)) install.packages("pacman")
pacman::p_load(dplyr, tidyr, tibble, stringr, purrr, ggplot2, patchwork, cowplot, writexl)

source("07_figures/a_scripts/00_theme.R")   # colors, theme_cr()
source("07_figures/fig_06_wgcna/a_scripts/fig_06_term_labels.R")   # GO_TERM_SHORT, go_display_label()

# --- 0: Configuration ----------------------------------------------------------
config <- list(
  tissue   = "muscle",
  fig_dir  = "07_figures/fig_06_wgcna/b_figures",
  data_dir = "07_figures/fig_06_wgcna/c_data"
)
config$wgcna_bundle <- file.path("05_wgcna/c_data", config$tissue,
                                 paste0("report_data_", config$tissue, ".rds"))
# DA results, used only for gene symbols when the WGCNA bundle's hub table
# has none (the plasma WGCNA script doesn't store a gene column)
config$limma_xlsx <- c(
  muscle = "03_differential_abundance/c_data/muscle/limma_results_all_muscle_cv.xlsx",
  plasma = "03_differential_abundance/c_data/plasma/limma_results_all_plasma.xlsx"
)[[config$tissue]]
dir.create(config$fig_dir,  recursive = TRUE, showWarnings = FALSE)
dir.create(config$data_dir, recursive = TRUE, showWarnings = FALSE)

FIG6 <- list(
  width        = 7.0,    # in -- full-page width (178 mm)
  row_h        = 0.65,  # in -- per module row; figure height = title strip + rows + x axes
  strip_h      = 0.25,   # in -- panel title strip
  rel_widths   = c(A = 0.95, B = 1.45, C = 3.05, D = 1.55),   # in, sum = width
  base_size    = 7,      # pt -- axis text / titles
  small_size   = 6,      # pt -- term and gene labels
  title_size   = 9,      # pt -- panel titles
  tag_size     = 11,     # pt -- panel letters
  label_mm     = 6 / .pt,   # 6 pt in mm, for geom_text
  title_indent = 14,     # pt -- title start, right of the panel letter
  row_gap      = 5,      # pt -- space between module rows
  n_terms      = 4,      # GO terms per module (panel C)
  term_chars   = 50,     # truncate GO term labels longer than this
  jaccard_max  = 0.5,    # drop a term sharing > this fraction of genes with a kept one
  n_hubs       = 5,      # hub proteins per module (panel D)
  bracket_p    = 0.05,   # draw eigengene contrast brackets below this FDR (p_adj)
  # Row / column delineation -- one switch:
  #   "boxes" = every module x panel cell gets a light fill + thin border,
  #             with faint value gridlines (rows and columns both read as cells)
  #   "bands" = alternating light shading on every other module row, open axes
  #   "none"  = original look (axis lines only, white background)
  cell_style   = "none",
  cell_fill    = "grey97",   # "boxes": cell background
  cell_border  = "grey70",   # "boxes": cell outline
  band_fill    = "grey93",   # "bands": shading on alternate rows
  grid_col     = "grey88"    # faint value gridlines ("boxes" and "bands")
)
stopifnot(FIG6$cell_style %in% c("boxes", "bands", "none"))

GROUP_LABELS <- c(CTL_T1 = "CTL", CRC_T1 = "CRC", CRC_T2 = "CRC+RET")

# Contrast brackets on panel B: x positions (CTL = 1, CRC = 2, CRC+RET = 3);
# tier 2 (the wide CTL -> CRC+RET span) sits above the two tier-1 spans
BRACKET_SPEC <- tribble(
  ~named_contrast, ~x1, ~x2, ~tier,
  "Cancer",          1,   2,   1,
  "Training",        2,   3,   1,
  "Residual",        1,   3,   2
)

PANEL_TITLES_F6 <- list(
  A = c("Modules",               "Proteins per module"),
  B = c("Eigengenes",            "Mean \u00b1 SE;\nbrackets FDR < 0.05"),
  C = c("Top GO:BP terms (ORA)",    sprintf("Top %d non-redundant terms, FDR < 0.05", FIG6$n_terms)),
  D = c("Hub proteins",          sprintf("Top %d by kME", FIG6$n_hubs))
)

# --- 1: Data prep ----------------------------------------------------------------
rd <- readRDS(config$wgcna_bundle)
group_col <- rd$config$group_col

# Module order: size-descending, grey (unassigned) dropped
module_sizes <- rd$module_membership %>%
  filter(module != "grey") %>%
  count(module, name = "n_proteins") %>%
  arrange(desc(n_proteins))
module_order <- module_sizes$module
module_sizes <- module_sizes %>% mutate(module = factor(module, levels = module_order))

# Text colour that reads on each module colour
on_module <- function(m) {
  rgb <- grDevices::col2rgb(m)
  lum <- (0.299 * rgb[1, ] + 0.587 * rgb[2, ] + 0.114 * rgb[3, ]) / 255
  ifelse(lum < 0.5, "white", "black")
}
module_cols <- setNames(module_order, module_order)   # WGCNA colour names are valid R colours

# B: eigengene mean +/- SE per module x group
traj <- rd$me_long %>%
  filter(module %in% module_order) %>%
  group_by(module, group = .data[[group_col]]) %>%
  summarise(mean = mean(eigengene, na.rm = TRUE),
            se   = sd(eigengene, na.rm = TRUE) / sqrt(sum(!is.na(eigengene))),
            n    = sum(!is.na(eigengene)), .groups = "drop") %>%
  mutate(module = factor(module, levels = module_order),
         group  = factor(group, levels = names(GROUP_LABELS)),
         x      = as.integer(group))

# bracket labels show p_adj = BH FDR across modules within contrast (05_wgcna 6b)
fmt_p <- function(p) ifelse(p < 0.001, "p < 0.001", sprintf("p = %.3f", p))

brackets <- rd$mc_long %>%
  filter(module %in% module_order) %>%
  inner_join(BRACKET_SPEC, by = "named_contrast") %>%
  mutate(module = factor(module, levels = module_order)) %>%
  dplyr::select(module, named_contrast, x1, x2, tier, estimate_oriented, p.value, p_adj)

# bracket heights: stacked above each module's highest mean + SE
traj_range <- traj %>%
  group_by(module) %>%
  summarise(top = max(mean + se), bottom = min(mean - se), .groups = "drop") %>%
  mutate(step = (top - bottom) * 0.28)
brackets_draw <- brackets %>%
  filter(p_adj < FIG6$bracket_p) %>%
  left_join(traj_range, by = "module") %>%
  mutate(y = top + step * (tier - 0.4), label = fmt_p(p_adj))
# invisible points so each facet's y-range includes its brackets + labels
traj_limits <- traj_range %>%
  left_join(brackets_draw %>% group_by(module) %>% summarise(ymax = max(y), .groups = "drop"),
            by = "module") %>%
  mutate(ymax = coalesce(ymax + step * 0.75, top + step * 0.2),
         ymin = bottom - step * 0.2) %>%
  dplyr::select(module, ymin, ymax) %>%
  pivot_longer(c(ymin, ymax), values_to = "y")

# C: top non-redundant GO terms per module
jaccard <- function(a, b) length(intersect(a, b)) / length(union(a, b))
select_nonredundant <- function(df, n, max_j) {
  genes <- strsplit(df$geneID, "/")
  keep <- integer(0)
  for (i in seq_len(nrow(df))) {
    if (length(keep) == n) break
    if (all(vapply(keep, function(k) jaccard(genes[[i]], genes[[k]]) <= max_j, logical(1))))
      keep <- c(keep, i)
  }
  df[keep, ]
}
truncate_label <- function(x, n) ifelse(nchar(x) > n, paste0(substr(x, 1, n - 3), "..."), x)

top_terms <- rd$ora_table %>%
  filter(module %in% module_order, p.adjust < 0.05) %>%
  arrange(module, p.adjust) %>%
  group_split(module) %>%
  map(select_nonredundant, n = FIG6$n_terms, max_j = FIG6$jaccard_max) %>%
  bind_rows() %>%
  mutate(module      = factor(module, levels = module_order),
         neg_log_fdr = -log10(p.adjust),
         # short name from fig_06_term_labels.R if listed, else the GO name
         term_label  = truncate_label(go_display_label(ID, Description), FIG6$term_chars)) %>%
  group_by(module) %>%
  mutate(rank = row_number()) %>%
  ungroup() %>%
  # empty slots for modules with fewer than n_terms terms, so every row
  # has the same bar spacing
  complete(module, rank = seq_len(FIG6$n_terms)) %>%
  group_by(module) %>%
  mutate(no_terms   = all(is.na(ID)),
         term_label = case_when(no_terms & rank == 1 ~ "No terms at FDR < 0.05",
                                TRUE ~ coalesce(term_label, ""))) %>%
  ungroup() %>%
  mutate(row_id = paste(module, rank, sep = "__")) %>%
  arrange(module, rank) %>%
  mutate(row_id = factor(row_id, levels = rev(row_id)))

# D: hub proteins (gene symbols from the DA results if the bundle lacks them)
hub_tbl <- rd$hub_proteins
if (!"gene" %in% names(hub_tbl)) {
  gene_map <- readxl::read_excel(config$limma_xlsx, sheet = 1) %>%
    distinct(protein = uniprot, gene) %>% filter(!is.na(gene)) %>% distinct(protein, .keep_all = TRUE)
  hub_tbl <- hub_tbl %>% left_join(gene_map, by = "protein")
}
top_hubs <- hub_tbl %>%
  filter(module %in% module_order) %>%
  mutate(display = coalesce(gene, protein)) %>%
  group_by(module) %>%
  slice_max(kME_own_module, n = FIG6$n_hubs, with_ties = FALSE) %>%
  mutate(rank = row_number(), row_id = paste(module, rank, sep = "__")) %>%
  ungroup() %>%
  mutate(module = factor(module, levels = module_order)) %>%
  arrange(module, rank) %>%
  mutate(row_id = factor(row_id, levels = rev(row_id)))
hub_labels <- setNames(top_hubs$display, as.character(top_hubs$row_id))

# --- 2: Panel builders ----------------------------------------------------------
# Shared row structure: facet_grid(module ~ .) in every panel, strips hidden,
# same row gap and the same bottom axis + axis title in every panel, so
# patchwork lines the module rows up across A-D.
theme_f6 <- function(grid = c("x", "y", "none")) {
  grid <- match.arg(grid)
  theme_cr(base_size = FIG6$base_size) +
    theme(axis.text          = element_text(colour = "black", size = FIG6$base_size, face = "plain"),
          axis.title         = element_text(size = FIG6$base_size, face = "bold"),
          strip.text         = element_blank(),
          strip.background   = element_blank(),
          panel.spacing.y    = unit(FIG6$row_gap, "pt"),
          axis.line          = element_line(linewidth = 0.3),
          axis.ticks         = element_line(linewidth = 0.3),
          legend.position    = "none",
          plot.margin        = margin(2, 4, 2, 2)) +
    theme_cells(grid)
}

# Delineation (FIG6$cell_style): theme part. grid = which value axis gets
# faint gridlines ("x" for A/C/D, "y" for B).
theme_cells <- function(grid = "none") {
  if (FIG6$cell_style == "none") return(theme())
  gl <- element_line(colour = FIG6$grid_col, linewidth = 0.2)
  t <- theme(panel.grid.major.x = if (grid == "x") gl else element_blank(),
             panel.grid.major.y = if (grid == "y") gl else element_blank(),
             panel.grid.minor   = element_blank())
  if (FIG6$cell_style == "boxes")
    t <- t + theme(panel.background = element_rect(fill = FIG6$cell_fill, colour = NA),
                   panel.border     = element_rect(fill = NA, colour = FIG6$cell_border, linewidth = 0.25),
                   axis.line        = element_blank(),
                   panel.spacing.y  = unit(FIG6$row_gap * 0.6, "pt"))
  t
}

# Delineation: layer part. "bands" shades every other module row (drawn
# first, under the data); nothing for the other styles.
band_layer <- function() {
  if (FIG6$cell_style != "bands") return(NULL)
  bands <- tibble(module = factor(module_order[seq(2, length(module_order), by = 2)],
                                  levels = module_order))
  geom_rect(data = bands, aes(xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf),
            fill = FIG6$band_fill, colour = NA, inherit.aes = FALSE)
}
facet_rows <- function(scales = "free_y") facet_grid(module ~ ., scales = scales)

make_panel_A <- function() {
  xmax <- max(module_sizes$n_proteins) * 1.35
  ggplot(module_sizes, aes(x = n_proteins, y = module, fill = module)) +
    band_layer() +
    geom_col(width = 0.55, colour = "grey20", linewidth = 0.2) +
    geom_text(aes(label = n_proteins), hjust = -0.2, size = FIG6$label_mm) +
    scale_fill_manual(values = module_cols) +
    scale_x_continuous(limits = c(0, xmax), breaks = scales::breaks_pretty(2),
                       expand = expansion(mult = c(0, 0))) +
    facet_rows() +
    labs(x = "Proteins (n)", y = NULL) +
    theme_f6("x") +
    theme(axis.text.y  = element_text(face = "bold", size = FIG6$base_size),
          axis.ticks.y = element_blank())
}

make_panel_B <- function() {
  ggplot(traj, aes(x = x, y = mean)) +
    band_layer() +
    geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey70") +
    geom_blank(data = traj_limits, aes(x = 2, y = y), inherit.aes = FALSE) +
    geom_line(aes(group = module, colour = module), linewidth = 0.6) +
    geom_errorbar(aes(ymin = mean - se, ymax = mean + se), width = 0.12, linewidth = 0.3) +
    geom_point(aes(fill = module), shape = 21, size = 1.6, stroke = 0.3, colour = "grey15") +
    geom_segment(data = brackets_draw, aes(x = x1 + 0.05, xend = x2 - 0.05, y = y, yend = y),
                 linewidth = 0.3, inherit.aes = FALSE) +
    geom_text(data = brackets_draw, aes(x = (x1 + x2) / 2, y = y, label = label),
              vjust = -0.25, size = 5.5 / .pt, inherit.aes = FALSE) +
    scale_colour_manual(values = module_cols) +
    scale_fill_manual(values = module_cols) +
    scale_x_continuous(breaks = 1:3, labels = unname(GROUP_LABELS), expand = expansion(add = 0.45)) +
    scale_y_continuous(breaks = scales::breaks_pretty(3)) +
    facet_rows() +
    labs(x = NULL, y = "Eigengene (a.u.)") +
    theme_f6("y") +
    theme(axis.title.x = element_text(size = FIG6$base_size, colour = NA),   # keeps rows aligned
          plot.margin  = margin(2, 8, 2, 2))
}

make_panel_C <- function() {
  xmax <- max(top_terms$neg_log_fdr, na.rm = TRUE) * 1.02
  ggplot(top_terms, aes(x = neg_log_fdr, y = row_id)) +
    band_layer() +
    geom_col(aes(fill = module), width = 0.78, alpha = 0.45) +
    geom_text(aes(x = xmax * 0.01, label = term_label, colour = no_terms,
                  fontface = ifelse(no_terms, "italic", "plain")), hjust = 0, size = FIG6$label_mm) +
    scale_colour_manual(values = c(`FALSE` = "black", `TRUE` = "grey45"), guide = "none") +
    scale_fill_manual(values = module_cols) +
    scale_x_continuous(limits = c(0, xmax), expand = expansion(mult = c(0, 0)),
                       breaks = scales::breaks_pretty(4)) +
    scale_y_discrete(labels = NULL) +
    facet_rows() +
    labs(x = expression(-log[10]~FDR), y = NULL) +
    theme_f6("x") +
    theme(axis.ticks.y = element_blank())
}

make_panel_D <- function() {
  ggplot(top_hubs, aes(x = kME_own_module, y = row_id)) +
    band_layer() +
    geom_segment(aes(x = 0.5, xend = kME_own_module, yend = row_id), linewidth = 0.3, colour = "grey60") +
    geom_point(aes(fill = module), shape = 21, size = 1.5, stroke = 0.3, colour = "grey15") +
    scale_fill_manual(values = module_cols) +
    scale_x_continuous(limits = c(0.5, 1), breaks = c(0.5, 0.75, 1),
                       labels = c("0.5", "0.75", "1"), expand = expansion(mult = c(0, 0.03))) +
    scale_y_discrete(labels = hub_labels) +
    facet_rows() +
    labs(x = "kME (own module)", y = NULL) +
    theme_f6("x") +
    theme(axis.text.y  = element_text(face = "italic", size = FIG6$small_size),
          axis.ticks.y = element_blank())
}

# Left edge of each panel's data area, in inches from the figure's left
# edge, read from the assembled patchwork (patchwork sizes the DATA areas
# by `widths` and adds each panel's own axis space, so the columns are not
# simply the rel_widths)
panel_lefts_in <- function(body, total_width) {
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  g <- patchwork::patchworkGrob(body)
  w <- g$widths
  is_null <- vapply(seq_along(w), function(i) grid::unitType(w[i]) == "null", logical(1))
  fixed_in <- grid::convertWidth(w[!is_null], "in", valueOnly = TRUE)
  null_val <- as.numeric(w[is_null])
  w_in <- numeric(length(w))
  w_in[!is_null] <- fixed_in
  w_in[is_null]  <- null_val / sum(null_val) * (total_width - sum(fixed_in))
  panel_cols <- sort(unique(g$layout$l[grepl("^panel", g$layout$name)]))
  vapply(panel_cols, function(l) sum(w_in[seq_len(l - 1)]), numeric(1))
}

# Title strip across the full width: each title + subtitle starts at its
# panel's data-area left edge; the panel letter sits title_indent to the
# left. Letter and title cap tops aligned (baselines placed from cap
# heights, as in fig_02 / fig_03).
title_strip_f6 <- function(lefts_in, keys = names(PANEL_TITLES_F6), width_in = FIG6$width) {
  pt_x <- function(pt) (pt / 72) / width_in
  pt_y <- function(pt) (pt / 72) / FIG6$strip_h
  cap <- 0.72
  base_title  <- 1 - pt_y(3 + cap * FIG6$title_size)
  base_letter <- 1 - pt_y(3 + cap * FIG6$tag_size)
  base_sub    <- base_title - pt_y(FIG6$base_size * 1.5)
  p <- ggdraw()
  for (i in seq_along(keys)) {
    x <- lefts_in[i] / width_in
    p <- p +
      draw_label(keys[i], x = max(x - pt_x(FIG6$title_indent), pt_x(0.5)), y = base_letter,
                 hjust = 0, vjust = 0, size = FIG6$tag_size, fontface = "bold") +
      draw_label(PANEL_TITLES_F6[[keys[i]]][1], x = x, y = base_title,
                 hjust = 0, vjust = 0, size = FIG6$title_size, fontface = "bold") +
      draw_label(PANEL_TITLES_F6[[keys[i]]][2], x = x, y = base_sub,
                 hjust = 0, vjust = 1, size = FIG6$base_size - 0.5, colour = colors$gray_dark,
                 lineheight = 0.95)
  }
  p
}

# --- 3: Assemble + save -----------------------------------------------------------
panels <- list(A = make_panel_A(), B = make_panel_B(), C = make_panel_C(), D = make_panel_D())
content_h   <- length(module_order) * FIG6$row_h + 0.45   # rows + x axes / axis titles
FIG6$height <- FIG6$strip_h + content_h

body  <- wrap_plots(panels, nrow = 1, widths = FIG6$rel_widths)   # aligns rows across panels
strip <- title_strip_f6(panel_lefts_in(body, FIG6$width))
fig_06 <- plot_grid(strip, body, ncol = 1, rel_heights = c(FIG6$strip_h, content_h))

stem <- file.path(config$fig_dir, paste0("fig_06_wgcna_", config$tissue))
ggsave(paste0(stem, ".pdf"), fig_06, width = FIG6$width, height = FIG6$height,
       units = "in", device = cairo_pdf)
ggsave(paste0(stem, ".png"), fig_06, width = FIG6$width, height = FIG6$height,
       units = "in", dpi = 600, bg = "white")

# --- 4: Companion workbook ----------------------------------------------------------
write_xlsx(list(
  README = tibble(Note = c(
    sprintf("Figure 6 (%s): WGCNA modules from the blood-adjusted network (05_wgcna). Rows = modules, largest first; grey (unassigned) omitted.", config$tissue),
    "Panel_A_Module_Size: proteins assigned to each module.",
    sprintf("Panel_B_Trajectory: eigengene mean +/- SE per group (%s). Panel_B_Contrasts: eigengene mixed-model contrasts (estimate_oriented follows the limma contrast direction); p.value = raw p, p_adj = BH FDR across modules within contrast; brackets drawn where p_adj < %.2f.",
            paste(GROUP_LABELS, collapse = ", "), FIG6$bracket_p),
    sprintf("Panel_C_GO_Terms: GO ORA per module (05_wgcna), FDR < 0.05; top %d by FDR after dropping terms with gene-set Jaccard > %.1f vs a higher-ranked kept term. plot_label = name on the plot (short names from fig_06_term_labels.R; truncated at %d characters); Description = full GO name.",
            FIG6$n_terms, FIG6$jaccard_max, FIG6$term_chars),
    sprintf("Panel_D_Hub_Proteins: top %d proteins per module by kME in own module.", FIG6$n_hubs),
    paste("Generated by fig_06_FINAL.R on", Sys.Date()))),
  Panel_A_Module_Size = module_sizes %>% mutate(module = as.character(module)),
  Panel_B_Trajectory  = traj %>% transmute(module = as.character(module), group = as.character(group),
                                           group_label = unname(GROUP_LABELS[as.character(group)]),
                                           n, mean, se),
  Panel_B_Contrasts   = brackets %>% mutate(module = as.character(module), drawn = p_adj < FIG6$bracket_p) %>%
                          dplyr::select(-x1, -x2, -tier),
  Panel_C_GO_Terms    = top_terms %>% filter(!is.na(ID)) %>% transmute(module = as.character(module), rank, ID, Description,
                                                plot_label = term_label,
                                                p.adjust, Count, GeneRatio, FoldEnrichment, geneID),
  Panel_D_Hub_Proteins = top_hubs %>% mutate(module = as.character(module)) %>%
                           dplyr::select(module, rank, protein, gene, kME_own_module, any_of("r_blood_raw"))
), file.path(config$data_dir, paste0("fig_06_wgcna_", config$tissue, "_data.xlsx")))

message("Done. Figure 6 written to: ", stem, ".pdf")

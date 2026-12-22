# =============================================================================
# fig_s_wgcna.R
# Supplementary figure -- WGCNA network construction and module preservation,
# muscle and plasma (one PDF, one page per tissue, same layout)
#
#   A  Scale-free topology fit (signed R^2) vs soft-thresholding power;
#      selected power highlighted, dashed line = R^2 target
#   B  Mean connectivity vs power
#   C  Protein clustering dendrogram (1 - TOM, average linkage) with module
#      colours: dynamic tree cut (before merging) and merged modules
#   D  Module preservation: Zsummary vs module size (Z > 2 = some evidence,
#      Z > 10 = strong evidence of preservation)
#   E  Module preservation: median rank vs module size (lower = better
#      preserved; size-independent)
#
# Preservation tests the whole-dataset modules in the CRC-only subset
# (modulePreservation, reference = whole dataset; see 05_wgcna section 5c).
# grey = unassigned proteins, gold = WGCNA's random reference module; both
# shown in D/E for calibration, as is standard.
#
# Input : 05_wgcna/c_data/<tissue>/report_data_<tissue>.rds (network, colours,
#         dendrogram, preservation, config)
#         expression the network was built on, to recompute the soft-threshold
#         fit (pickSoftThreshold is deterministic, so this reproduces it exactly):
#           muscle -- 05_wgcna/c_data/muscle/expr_blood_adjusted_muscle.rds
#           plasma -- 02_imputation/c_data/plasma/plasma_imputed_dalist.RDS
# Output: 07_figures/fig_s_wgcna/b_figures/fig_s_wgcna.pdf (+ PNG per tissue)
#         07_figures/fig_s_wgcna/c_data/fig_s_wgcna_data.xlsx
#
# Uses the shared publication layer in 00_theme.R (built at print size).
# =============================================================================

setwd(rprojroot::find_rstudio_root_file())
if (!requireNamespace("pacman", quietly = TRUE)) install.packages("pacman")
pacman::p_load(dplyr, tidyr, tibble, purrr, ggplot2, ggrepel, patchwork, cowplot, writexl, WGCNA)

source("07_figures/a_scripts/00_theme.R")   # colors, theme_fig(), fig_with_title(), fig_save()

# --- 0: Configuration ----------------------------------------------------------
config <- list(
  bundle = c(Muscle = "05_wgcna/c_data/muscle/report_data_muscle.rds",
             Plasma = "05_wgcna/c_data/plasma/report_data_plasma.rds"),
  expr   = c(Muscle = "05_wgcna/c_data/muscle/expr_blood_adjusted_muscle.rds",
             Plasma = "02_imputation/c_data/plasma/plasma_imputed_dalist.RDS"),
  fig_dir  = "08_supplements/supp_wgcna/b_figures",
  data_dir = "08_supplements/supp_wgcna/c_data"
)
dir.create(config$fig_dir,  recursive = TRUE, showWarnings = FALSE)
dir.create(config$data_dir, recursive = TRUE, showWarnings = FALSE)

NETWORK_NOTE <- c(
  Muscle = "Network built on blood_pct-adjusted, imputed log2 intensities.",
  Plasma = "Network built on imputed log2 intensities (no blood adjustment)."
)
PAGE_W <- FIG_PUB$width

# --- 1: Data prep ----------------------------------------------------------------
load_expr <- function(tissue) {
  x <- readRDS(config$expr[[tissue]])
  if (is.list(x) && !is.null(x$data)) x <- t(as.matrix(x$data))   # DAList: proteins x samples
  x <- as.matrix(x)
  gsg <- WGCNA::goodSamplesGenes(x, verbose = 0)                  # as in the WGCNA script
  x[gsg$goodSamples, gsg$goodGenes, drop = FALSE]
}

# hclust -> line segments (same layout as plot(hclust, hang = 0.03), as in
# WGCNA's plotDendroAndColors): leaves at x = 1..n, each leaf hanging a short
# distance below the merge it joins
dendro_segments <- function(hc, hang = 0.03) {
  n <- length(hc$order)
  pos <- numeric(n); pos[hc$order] <- seq_len(n)
  node_x <- numeric(n - 1); node_y <- hc$height
  drop <- hang * diff(range(hc$height))
  leaf_y <- numeric(n)
  for (k in seq_len(n - 1)) for (j in 1:2) {
    i <- hc$merge[k, j]; if (i < 0) leaf_y[-i] <- hc$height[k] - drop
  }
  xy <- function(i) if (i < 0) c(pos[-i], leaf_y[-i]) else c(node_x[i], node_y[i])
  segs <- vector("list", n - 1)
  for (k in seq_len(n - 1)) {
    a <- xy(hc$merge[k, 1]); b <- xy(hc$merge[k, 2])
    node_x[k] <- (a[1] + b[1]) / 2
    h <- hc$height[k]
    segs[[k]] <- rbind(c(a[1], a[2], a[1], h), c(b[1], b[2], b[1], h), c(a[1], h, b[1], h))
  }
  setNames(as.data.frame(do.call(rbind, segs)), c("x", "y", "xend", "yend"))
}

prep_tissue <- function(tissue) {
  rd   <- readRDS(config$bundle[[tissue]])
  cfg  <- rd$config
  expr <- load_expr(tissue)

  sft <- WGCNA::pickSoftThreshold(expr, powerVector = cfg$power_range,
                                  networkType = cfg$network_type, verbose = 0)$fitIndices %>%
    as_tibble() %>%
    mutate(signed_r2 = -sign(slope) * SFT.R.sq, selected = Power == rd$soft_power)
  if (!isTRUE(any(sft$selected)) ||
      sft$Power[which(sft$signed_r2 >= cfg$r_squared)[1]] != rd$soft_power)
    warning(tissue, ": recomputed soft-threshold fit does not reproduce the stored power (",
            rd$soft_power, ") -- check that config$expr points at the network's input.")

  # dendrogram + colour rows (single block)
  hc  <- rd$net$dendrograms[[1]]
  blk <- rd$net$blockGenes[[1]]
  merged   <- WGCNA::labels2colors(rd$net$colors)[blk]
  # dynamic-tree-cut colours relabelled to agree with the merged colours
  # wherever possible (WGCNA::matchLabels), so unchanged modules keep their colour
  unmerged <- WGCNA::matchLabels(WGCNA::labels2colors(rd$net$unmergedColors),
                                 WGCNA::labels2colors(rd$net$colors))[blk]
  leaf_x   <- integer(length(blk)); leaf_x[hc$order] <- seq_along(hc$order)
  colour_rows <- bind_rows(
    tibble(x = leaf_x, colour = unmerged, row = "Dynamic tree cut"),
    tibble(x = leaf_x, colour = merged,   row = "Merged modules")
  ) %>% mutate(row = factor(row, levels = c("Dynamic tree cut", "Merged modules")))

  # preservation (reference = whole dataset, test = CRC only)
  z   <- rd$mod_preservation$preservation$Z[[1]][["inColumnsAlsoPresentIn.crc_only"]]
  obs <- rd$mod_preservation$preservation$observed[[1]][["inColumnsAlsoPresentIn.crc_only"]]
  pres <- tibble(module = rownames(z), moduleSize = z$moduleSize,
                 Zsummary = z$Zsummary.pres, Zdensity = z$Zdensity.pres,
                 Zconnectivity = z$Zconnectivity.pres) %>%
    left_join(tibble(module = rownames(obs), medianRank = obs$medianRank.pres), by = "module") %>%
    mutate(type = ifelse(module %in% c("grey", "gold"), "reference", "module"))

  list(tissue = tissue, cfg = cfg, power = rd$soft_power, sft = sft,
       segs = dendro_segments(hc), colour_rows = colour_rows, n_leaves = length(blk),
       n_samples = nrow(expr), pres = pres,
       n_modules = length(setdiff(unique(merged), "grey")),
       n_unmerged = length(setdiff(unique(unmerged), "grey")))
}

tissues <- map(set_names(names(config$bundle)), prep_tissue)

# --- 2: Panel builders -------------------------------------------------------------
panel_A <- function(d) {
  ggplot(d$sft, aes(Power, signed_r2)) +
    geom_hline(yintercept = d$cfg$r_squared, linetype = "22", linewidth = 0.35, colour = colors$red) +
    geom_line(linewidth = 0.3, colour = "grey60") +
    geom_point(aes(fill = selected), shape = 21, size = 1.6, stroke = 0.3) +
    geom_text(data = filter(d$sft, selected), aes(label = paste0("\u03b2 = ", Power)),
              vjust = 2, size = fig_pt(FIG_PUB$small_size), fontface = "bold") +
    scale_fill_manual(values = c(`FALSE` = "white", `TRUE` = "black"), guide = "none") +
    scale_y_continuous(limits = c(min(0, min(d$sft$signed_r2)), 1), breaks = seq(0, 1, 0.25)) +
    labs(x = expression("Soft-thresholding power ("*beta*")"),
         y = expression("Scale-free fit (signed "*R^2*")")) +
    theme_fig()
}

panel_B <- function(d) {
  ggplot(d$sft, aes(Power, mean.k.)) +
    geom_line(linewidth = 0.3, colour = "grey60") +
    geom_point(aes(fill = selected), shape = 21, size = 1.6, stroke = 0.3) +
    geom_text(data = filter(d$sft, selected), aes(label = sprintf("k = %.1f", mean.k.)),
              hjust = -0.25, vjust = -0.6, size = fig_pt(FIG_PUB$small_size), fontface = "bold") +
    scale_fill_manual(values = c(`FALSE` = "white", `TRUE` = "black"), guide = "none") +
    scale_y_log10(labels = scales::label_number(accuracy = 0.1, drop0trailing = TRUE)) +
    labs(x = expression("Soft-thresholding power ("*beta*")"), y = "Mean connectivity (log scale)") +
    theme_fig()
}

panel_C <- function(d) {
  tree <- ggplot(d$segs) +
    geom_segment(aes(x = x, y = y, xend = xend, yend = yend), linewidth = 0.12, colour = "grey20") +
    scale_x_continuous(limits = c(0.5, d$n_leaves + 0.5), expand = c(0, 0)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.02))) +
    labs(x = NULL, y = "Height (1 \u2212 TOM)") +
    theme_fig() +
    theme(axis.line.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          plot.margin = margin(2, 4, 0, 2))
  bars <- ggplot(d$colour_rows, aes(x = x, y = row, fill = colour)) +
    geom_tile(height = 0.9) +
    scale_fill_identity() +
    scale_x_continuous(limits = c(0.5, d$n_leaves + 0.5), expand = c(0, 0)) +
    scale_y_discrete(limits = rev(levels(d$colour_rows$row))) +
    labs(x = sprintf("%s proteins", format(d$n_leaves, big.mark = ",")), y = NULL) +
    theme_fig() +
    theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text.x = element_blank(),
          axis.text.y = element_text(size = FIG_PUB$small_size), plot.margin = margin(0, 4, 2, 2))
  tree / bars + plot_layout(heights = c(4, 1))
}

panel_pres <- function(d, y, ylab, ref_lines, reverse = FALSE) {
  df <- d$pres
  p <- ggplot(df, aes(moduleSize, .data[[y]])) +
    { if (length(ref_lines)) geom_hline(yintercept = ref_lines, linetype = "22", linewidth = 0.35,
                                         colour = c(colors$blue, colors$red)[seq_along(ref_lines)]) } +
    geom_point(aes(fill = module), shape = 21, size = 2.2, stroke = 0.3, colour = "black") +
    geom_text_repel(aes(label = module), size = fig_pt(5.5), min.segment.length = 0.1,
                    box.padding = 0.25, point.padding = 0.15, segment.size = 0.2, seed = 1,
                    fontface = ifelse(df$type == "reference", "italic", "plain")) +
    scale_fill_identity() +
    scale_x_log10(breaks = c(10, 20, 30, 50, 100, 200, 300, 500, 1000)) +
    labs(x = "Module size (proteins, log scale)", y = ylab) +
    theme_fig()
  if (reverse) p <- p + scale_y_reverse(breaks = scales::breaks_pretty(5))
  else p <- p + scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.08)))
  p
}

# --- 3: Page assembly ----------------------------------------------------------------
build_page <- function(d) {
  W <- PAGE_W; half <- W / 2
  h1 <- 2.2; h2 <- 2.7; h3 <- 2.4
  row1 <- plot_grid(
    fig_with_title(panel_A(d), "A", "Scale-free topology",
                   sprintf("Signed network; dashed = R\u00b2 %.2f target; \u03b2 = %d selected",
                           d$cfg$r_squared, d$power), half, h1),
    fig_with_title(panel_B(d), "B", "Mean connectivity", "Per protein, at each power", half, h1),
    nrow = 1)
  row2 <- fig_with_title(panel_C(d), "C", "Protein clustering and modules",
                         sprintf("1 \u2212 TOM, average linkage; %d dynamic-tree-cut modules merged to %d (cut height %.2f, min size %d); grey = unassigned",
                                 d$n_unmerged, d$n_modules, d$cfg$merge_cut_height, d$cfg$min_module_size),
                         W, h2)
  row3 <- plot_grid(
    fig_with_title(panel_pres(d, "Zsummary", expression(Z[summary]), c(2, 10)), "D",
                   "Module preservation", "CRC-only vs whole dataset; dashed = Z 2 and 10", half, h3),
    fig_with_title(panel_pres(d, "medianRank", "Median rank", numeric(0), reverse = TRUE), "E",
                   "Preservation median rank", "Lower = better preserved; size-independent", half, h3),
    nrow = 1)
  header <- ggdraw() +
    draw_label(d$tissue, x = 0.005, hjust = 0, size = FIG_PUB$title_size + 2, fontface = "bold") +
    draw_label(NETWORK_NOTE[[d$tissue]], x = 0.995, hjust = 1, size = FIG_PUB$sub_size,
               colour = colors$gray_dark)
  note <- ggdraw() + draw_label(
    sprintf("grey = unassigned proteins; gold = WGCNA's random reference module (%d permutations). Both shown for calibration.",
            d$cfg$n_permutations),
    x = 0.005, hjust = 0, size = FIG_PUB$sub_size, colour = colors$gray_dark)
  h_head <- 0.3; h_note <- 0.22
  list(plot = plot_grid(header, row1, row2, row3, note, ncol = 1,
                        rel_heights = c(h_head, h1, h2, h3, h_note)),
       h = h_head + h1 + h2 + h3 + h_note)
}

pages <- map(tissues, build_page)
page_h <- max(map_dbl(pages, "h"))
pdf_path <- file.path(config$fig_dir, "fig_s_wgcna.pdf")
grDevices::cairo_pdf(pdf_path, width = PAGE_W, height = page_h, onefile = TRUE)
walk(pages, ~ print(.x$plot))
grDevices::dev.off()
iwalk(pages, ~ fig_save(.x$plot, file.path(config$fig_dir, paste0("fig_s_wgcna_", tolower(.y))),
                        PAGE_W, page_h))

# --- 4: Companion workbook ------------------------------------------------------------
write_xlsx(list(
  README = tibble(Note = c(
    "Soft_threshold: WGCNA::pickSoftThreshold fit indices recomputed on the network's input expression (signed network); signed_r2 = -sign(slope) * SFT.R.sq; selected = power used for the network.",
    "Preservation: modulePreservation Z statistics (Zsummary, Zdensity, Zconnectivity) and observed medianRank, reference = whole dataset, test = CRC-only samples. Z > 10 strong, 2-10 moderate, < 2 no evidence of preservation.",
    "Network_settings: parameters from the WGCNA results bundle.",
    paste("Generated by fig_s_wgcna.R on", Sys.Date()))),
  Soft_threshold   = imap_dfr(tissues, ~ mutate(.x$sft, tissue = .y, .before = 1)),
  Preservation     = imap_dfr(tissues, ~ mutate(.x$pres, tissue = .y, .before = 1)),
  Network_settings = imap_dfr(tissues, ~ tibble(
    tissue = .y, soft_power = .x$power, r2_target = .x$cfg$r_squared,
    network_type = .x$cfg$network_type, tom_type = .x$cfg$tom_type,
    min_module_size = .x$cfg$min_module_size, merge_cut_height = .x$cfg$merge_cut_height,
    deep_split = .x$cfg$deep_split, n_permutations = .x$cfg$n_permutations,
    n_samples = .x$n_samples, n_proteins = .x$n_leaves,
    n_modules_unmerged = .x$n_unmerged, n_modules = .x$n_modules))
), file.path(config$data_dir, "fig_s_wgcna_data.xlsx"))

message("Done. WGCNA supplement written to ", pdf_path)

# =============================================================================
# fig_01.R
# Figure 1 -- Proteome summary (publication layout, 178 mm / 7 in wide)
#
# Layout: top row A | B | C, bottom row D | E.
#   A  Coverage: proteins quantified per tissue
#   B  Differential abundance: DAPs per contrast at each threshold, muscle and
#      plasma side by side in one plot. Within each tissue, one bar per
#      threshold (p, Pi, FDR < 0.05, left to right); Up (red) above zero, Down
#      (blue) below; darker = stricter threshold.
#   C  Pathway enrichment: significant GSEA pathways per contrast, same
#      layout; stacks shaded by database, Up = NES > 0, Down = NES < 0.
#   D  Contrast overlap: UpSet of Pi < 0.05 DAPs, muscle + plasma
#   E  Within-group variability: per-protein CV (normalized data), per tissue
#
# THRESHOLDS (panel B): each bar counts every protein passing that threshold,
# so a protein can appear in more than one bar (the thresholds overlap, and
# are not nested: Pi = p^|logFC| can pass with p >= 0.05 when |logFC| > 1).
#
# GSEA counts (panel C) come from the pathway consolidation RDS and exclude
# redundant pathways (see GSEA_COUNT_MODE).
#
# Sizing and styling follow the shared publication layer in 00_theme.R
# (FIG_PUB / theme_fig / fig_with_title / fig_save): every panel is drawn at
# print size, each panel has a title strip, and panel subtitles go to
# fig_01_legend_notes.txt for the legend.
#
# Inputs : 03_differential_abundance/c_data/{muscle,plasma}/limma_results_all_*.xlsx
#          04_pathway_analysis/c_data/gsea_consolidated/gsea_pathway_data_consolidated.rds
#          01_normalization/c_data/{muscle,plasma}/02_normalized_data_*.RDS
# Outputs: 07_figures/fig_01_summary/b_figures/fig_01.pdf/.png (+ legend notes,
#            single panels fig_01_A ... fig_01_E)
#          07_figures/fig_01_summary/c_data/fig_01_data.xlsx
# =============================================================================

# --- 0: Setup ------------------------------------------------------------------
setwd(rprojroot::find_rstudio_root_file())
if (!requireNamespace("pacman", quietly = TRUE)) install.packages("pacman")
pacman::p_load(readxl, readr, dplyr, tidyr, tibble, stringr, purrr, ggplot2,
               patchwork, cowplot, scales, openxlsx, car)

config <- list(
  limma_muscle = "03_differential_abundance/c_data/muscle/limma_results_all_muscle_cv.xlsx",   # blood-adjusted
  limma_plasma = "03_differential_abundance/c_data/plasma/limma_results_all_plasma.xlsx",
  gsea_data    = "04_pathway_analysis/c_data/gsea_consolidated/gsea_pathway_data_consolidated.rds",
  norm_muscle  = "01_normalization/c_data/muscle/02_normalized_data_muscle.RDS",
  norm_plasma  = "01_normalization/c_data/plasma/02_normalized_data_plasma.RDS",
  theme_file   = "07_figures/a_scripts/00_theme.R",
  fig_dir      = "07_figures/fig_01_summary/b_figures",
  data_dir     = "07_figures/fig_01_summary/c_data",
  out_stem     = "fig_01"
)
dir.create(config$fig_dir,  showWarnings = FALSE, recursive = TRUE)
dir.create(config$data_dir, showWarnings = FALSE, recursive = TRUE)

source(config$theme_file)   # colors, FIG_PUB, theme_fig(), fig_with_title(), fig_save()
FIG_PUB$letter_case <- "upper"   # this figure: panels labelled A-E (00_theme.R default is a-f)

# Green / blue / red family: vivid (colors$*_vivid*, as Fig 5) or the original
# muted shades. Database and tissue colours are unaffected.
VIVID <- TRUE
pc <- function(hue, shade = "") col_pick(hue, shade, vivid = VIVID)

# --- 0b: Print sizing (inches / pt / mm) -------------------------------------------
# Text sizes come from FIG_PUB (00_theme.R) so every figure matches
FIG <- list(
  width       = FIG_PUB$width,               # in -- full-page width (178 mm)
  row_heights = c(2.5, 2.5),                 # in -- rows: A+B+C, D+E (incl. title strips)
  widths_top  = c(1.15, 2.7, 3.15),          # in -- A, B, C (sum = width)
  w_D         = 4.3,                         # in -- panel D width in row 2 (E gets the rest)
  bar_width   = 0.36,                        # B/C: per-tissue bar width (contrast spacing = 1)
  tissue_gap  = 0.3,                         # B/C: half-distance between the muscle and plasma bars
  # B/C y axis: "identity" = linear counts; "signed_sqrt" = square-root axis
  # (both directions) so plasma's small counts are visible next to muscle's
  y_trans     = "identity",
  base_size   = FIG_PUB$base_size,           # pt -- axis text, axis titles
  title_size  = FIG_PUB$base_size + 1,       # pt -- tissue titles inside panels
  label_size  = fig_pt(FIG_PUB$small_size),  # mm -- bar count labels (6 pt)
  small_label = fig_pt(5.5),                 # mm -- crowded labels: GSEA bars, UpSet bars, CV medians
  dodge_label = fig_pt(4.5),                 # mm -- B: count above / below each threshold bar
  dodge_bar   = 0.12,                        # B: width of one threshold bar (contrast spacing = 1)
  dodge_step  = 0.14,                        # B: distance between neighbouring threshold bars
  line        = FIG_PUB$line,                # mm -- bar outlines, reference lines
  dot_size    = 1.5                          # UpSet matrix dots
)

# Panel titles / subtitles (title strip above each panel)
PANEL_TITLES <- list(
  A = c("Coverage",                 "Proteins quantified"),
  B = c("Differential abundance",   "DAPs per contrast at each threshold"),
  C = c("Pathway enrichment",       "GSEA, non-redundant pathways, FDR < 0.05"),
  D = c("Contrast overlap",         "Π < 0.05 DAPs shared between contrasts"),
  E = c("Within-group variability", "Per-protein CV, median [95% CI]")
)

# --- 0c: Shared constants ---------------------------------------------------------
thresh      <- 0.05
adjp_thresh <- 0.05
pi_thresh   <- 0.05

# "representative": count only redundancy-filter survivors (excludes
#   near-duplicate pathways within a comparison x database, per the pooled
#   greedy filter in 04_pathway_analysis/a_scripts/02_gsea_pathway_consolidation_FINAL.R).
#   Matches what the other GSEA figures show.
# "raw": count every significant pathway regardless of redundancy.
GSEA_COUNT_MODE <- "representative"
gsea_group      <- "SURV"   # group column added by the consolidation script

TISSUES    <- c("Muscle", "Plasma")
DIRECTIONS <- c("Up", "Down")
TIERS      <- c("FDR < 0.05", "Π < 0.05", "p < 0.05")   # strictest -> least strict
THRESH_X   <- rev(TIERS)                                    # panel B bar order, left to right: p, Π, FDR

gsea_comps <- c("Cancer", "Residual", "Training")
comp_labels <- c(Cancer = "CRC vs CTL", Residual = "CRC+RET vs CTL", Training = "CRC+RET vs CRC")
SET_LABELS  <- comp_labels   # UpSet set names (exports)
# Short contrast names for the plot axes (B, C, D); exports keep the full names
CONTRAST_SHORT <- c(Cancer = "Cancer", Residual = "Residual", Training = "Training")

db_slots <- c(
  gsea_bp_clean = "GO:BP",
  gsea_cc_clean = "GO:CC",
  gsea_mf_clean = "GO:MF",
  gsea_bp_slim  = "GO Slim",
  gsea_kegg     = "KEGG",
  gsea_reactome = "Reactome",
  gsea_hall     = "Hallmark"
)

# Tissue colours (panel A bars, tissue labels) and background tints
tissue_colors <- c(Muscle = colors$pink_dark, Plasma = colors$aqua_dark)
BG_COLORS <- c(Muscle = scales::alpha(colors$pink, 0.2),
               Plasma = scales::alpha(colors$aqua, 0.2))

DIR_COLORS <- c(Up = pc("red"), Down = pc("blue"), Mixed = colors$purple)   # panel D

CRCvCTL_GROUPS <- c("CTL", "CRC", "CRC+RET")                                 # panel E
GROUP_COLOURS_LIGHT <- c(CTL = pc("green", "light"), CRC = pc("blue", "light"), `CRC+RET` = pc("red", "light"))

# Shared publication theme for every panel: theme_fig() (00_theme.R) plus no x ticks
theme_pub <- function() {
  theme_fig(base_size = FIG$base_size) +
    theme(
      axis.text.x  = element_text(lineheight = 0.9),
      axis.ticks.x = element_blank(),
      plot.title   = element_text(size = FIG$title_size, face = "bold", margin = margin(b = 2)),
      plot.margin  = margin(3, 4, 2, 3)
    )
}
# whole-number axis breaks for count axes (avoids 0.5 / 1.5 on small counts)
int_breaks <- function(lims) { b <- pretty(lims, n = 4); b[b >= 0 & b == round(b)] }

tissue_title <- function(tissue) {
  theme(plot.title = element_text(colour = tissue_colors[[tissue]], size = FIG$title_size,
                                  face = "bold", margin = margin(b = 2)))
}

# --- 1: Load data ------------------------------------------------------------------
limma_results <- list(
  muscle = setNames(lapply(gsea_comps, \(sh) read_excel(config$limma_muscle, sheet = sh)), gsea_comps),
  plasma = setNames(lapply(gsea_comps, \(sh) read_excel(config$limma_plasma, sheet = sh)), gsea_comps)
)

# GSEA: consolidated pathway data. gsea_supp_full carries every tested pathway
# (tagged with tissue/comparison/database/significant); representative_lookup
# flags which (tissue, database, ID) survived the pooled redundancy filter.
if (!file.exists(config$gsea_data)) {
  stop("Consolidated GSEA data not found at ", config$gsea_data,
       " -- run 04_pathway_analysis/a_scripts/02_gsea_pathway_consolidation_FINAL.R first.")
}
gsea_pathway_data     <- readRDS(config$gsea_data)
gsea_supp_full        <- gsea_pathway_data$gsea_supp_full        %>% filter(group == gsea_group)
representative_lookup <- gsea_pathway_data$representative_lookup %>% filter(group == gsea_group)

norm_m <- readRDS(config$norm_muscle)
norm_p <- readRDS(config$norm_plasma)

# --- 2: Panel A -- proteins quantified ---------------------------------------------
# Universe size = rows in any one contrast sheet (same limma model, only the
# contrast differs).
total_df <- tibble(
  tissue = factor(TISSUES, levels = TISSUES),
  n      = c(nrow(limma_results$muscle$Cancer), nrow(limma_results$plasma$Cancer))
)

p_protein_counts <- ggplot(total_df, aes(x = tissue, y = n, fill = tissue)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = comma(n)), vjust = -0.4, size = FIG$label_size, fontface = "bold") +
  scale_fill_manual(values = tissue_colors, guide = "none") +
  scale_y_continuous(limits = c(0, max(total_df$n) * 1.15), expand = c(0, 0)) +
  labs(x = NULL, y = "Proteins quantified (n)") +
  theme_pub() +
  theme(axis.text.y  = element_blank(),
        axis.ticks.y = element_blank(),
        axis.line.y  = element_blank(),
        axis.text.x  = element_text(face = "bold", colour = "black"))

# --- 3: Panels B and C -- diverging tissue-paired bars --------------------------------
# Shades per direction (Up = red, Down = blue), dark (strictest tier /
# first database) -> light
direction_ramp <- function(direction, n) {
  base <- if (direction == "Up") c(pc("red", "dark"), pc("red"), pc("red", "light"))
          else                   c(pc("blue", "dark"), pc("blue"), pc("blue", "light"))
  grDevices::colorRampPalette(base)(n)
}
fill_map <- function(levels) {
  unlist(lapply(DIRECTIONS, function(d)
    setNames(direction_ramp(d, length(levels)), paste(d, levels, sep = "|"))))
}

signed_sqrt_trans <- scales::trans_new(
  "signed_sqrt",
  transform = function(x) sign(x) * sqrt(abs(x)),
  inverse   = function(x) sign(x) * x^2
)

# Panel B data: one row per tissue x contrast x direction x threshold; n =
# proteins passing that threshold (overlapping counts, not exclusive tiers)
build_dap_counts <- function() {
  imap_dfr(limma_results, function(res, tissue) {
    imap_dfr(res, function(df, comp) {
      df |>
        mutate(direction = if_else(logFC > 0, "Up", "Down")) |>
        group_by(direction) |>
        summarise(`FDR < 0.05` = sum(adj.P.Val < adjp_thresh, na.rm = TRUE),
                  `Π < 0.05`   = sum(Pi.Val    < pi_thresh,   na.rm = TRUE),
                  `p < 0.05`   = sum(P.Value   < thresh,      na.rm = TRUE),
                  .groups = "drop") |>
        pivot_longer(-direction, names_to = "threshold", values_to = "n") |>
        mutate(tissue = str_to_title(tissue), comparison = comp)
    })
  }) |>
    complete(tissue = TISSUES, comparison = gsea_comps, direction = DIRECTIONS,
             threshold = TIERS, fill = list(n = 0L)) |>
    mutate(tissue     = factor(tissue, levels = TISSUES),
           comparison = factor(comparison, levels = gsea_comps),
           direction  = factor(direction, levels = DIRECTIONS),
           threshold  = factor(threshold, levels = TIERS))
}

# Panel C data: one row per tissue x contrast x direction x database
significant_pathways <- function() {
  base <- gsea_supp_full |> filter(comparison %in% gsea_comps, significant)
  if (GSEA_COUNT_MODE == "representative") {
    base <- base |> semi_join(representative_lookup, by = c("tissue", "database", "ID"))
  } else if (GSEA_COUNT_MODE != "raw") {
    stop("GSEA_COUNT_MODE must be 'representative' or 'raw'")
  }
  base |> mutate(tissue = as.character(tissue), database = as.character(database),
                 direction = if_else(NES > 0, "Up", "Down"))
}

build_pathway_direction <- function() {
  significant_pathways() |>
    count(tissue, comparison, direction, database, name = "n") |>
    complete(tissue = TISSUES, comparison = gsea_comps, direction = DIRECTIONS,
             database = unname(db_slots), fill = list(n = 0L)) |>
    mutate(tissue     = factor(tissue, levels = TISSUES),
           comparison = factor(comparison, levels = gsea_comps),
           direction  = factor(direction, levels = DIRECTIONS),
           database   = factor(database, levels = unname(db_slots)))
}

# Stack segments by hand (rects, not geom_col) so a square-root axis
# transforms each segment's bounds rather than stacking transformed values.
# level_col: the factor whose order sets the stack (first level next to zero)
stack_segments <- function(df, level_col) {
  df |>
    arrange(tissue, comparison, direction, .data[[level_col]]) |>
    group_by(tissue, comparison, direction) |>
    mutate(sgn  = if_else(direction == "Up", 1, -1),
           top  = cumsum(n),
           ymax = sgn * top,
           ymin = sgn * (top - n),
           x    = as.numeric(comparison) +
                  if_else(tissue == "Muscle", -FIG$tissue_gap, FIG$tissue_gap),
           hw   = FIG$bar_width / 2,
           fill_key = paste(direction, .data[[level_col]], sep = "|")) |>
    ungroup()
}

# Side-by-side bars: one per level, centred in each tissue's half of the
# contrast slot, in the order of x_order (left to right)
dodge_segments <- function(df, level_col, x_order) {
  k <- length(x_order)
  df |>
    mutate(sgn  = if_else(direction == "Up", 1, -1),
           ymin = 0,
           ymax = sgn * n,
           pos  = match(as.character(.data[[level_col]]), x_order),
           x    = as.numeric(comparison) + if_else(tissue == "Muscle", -0.24, 0.24) +
                  (pos - (k + 1) / 2) * FIG$dodge_step,
           hw   = FIG$dodge_bar / 2,
           fill_key = paste(direction, .data[[level_col]], sep = "|"))
}

bar_totals <- function(seg) {
  seg |>
    group_by(tissue, comparison, direction, x, sgn) |>
    summarise(total = sum(n), .groups = "drop")
}

# Legends are drawn inside the plot to save space:
#   * Up / Down colour key in one top corner (dir_key = "right" / "left")
#   * shade key (tiers or databases) in grayscale along the bottom
#   * tissue names over one contrast's tinted halves (tissue_slot), so the
#     muscle / plasma backgrounds are identified without a separate legend
# levels = shade order, darkest first; key_order = order the shade key lists
# them in (default levels). total_size = size of the count labels at bar ends.
# Positions are set in transformed y units (to_t / from_t) so they hold for
# both the linear and square-root axes.
make_diverging_plot <- function(seg, fill_values, y_title, levels,
                                dir_key = "right", tissue_slot = 1, key_order = levels,
                                total_size = FIG$small_label) {
  totals <- bar_totals(seg)
  y_lim  <- max(abs(c(seg$ymin, seg$ymax)), 1)
  sq     <- FIG$y_trans == "signed_sqrt"
  y_scale_trans <- if (sq) signed_sqrt_trans else "identity"
  to_t   <- function(v) if (sq) sign(v) * sqrt(abs(v)) else v
  from_t <- function(v) if (sq) sign(v) * v^2 else v
  top    <- to_t(y_lim)                 # tallest stack, transformed units
  pad    <- 0.04 * top
  totals <- totals |> mutate(label_y = from_t(to_t(sgn * total) + sgn * pad))

  # headroom: top band for the Up/Down key + tissue names, bottom band for
  # the grayscale shade key
  y_hi <- top * 1.42
  y_lo <- -top * 1.62
  n_contr <- length(gsea_comps)

  # tissue tint behind each tissue's bar (left half = muscle, right = plasma)
  tint <- expand_grid(comparison = seq_len(n_contr), tissue = TISSUES) |>
    mutate(xmin = comparison + if_else(tissue == "Muscle", -0.48, 0),
           xmax = comparison + if_else(tissue == "Muscle", 0, 0.48),
           fill = unname(BG_COLORS[tissue]))

  # Up / Down key (top corner)
  key_y  <- from_t(c(Up = top * 1.30, Down = top * 1.15))
  sw_h   <- 0.06 * top
  dir_df <- tibble(direction = DIRECTIONS,
                   y = unname(key_y[DIRECTIONS]),
                   fill = unname(sapply(DIRECTIONS, function(d) direction_ramp(d, 3)[2])))
  if (dir_key == "right") {
    sw_x <- n_contr + 0.40; txt_x <- n_contr + 0.33; txt_h <- 1
  } else {
    sw_x <- 0.60;           txt_x <- 0.67;           txt_h <- 0
  }

  # grayscale shade key (bottom): swatch + label pairs, one row for up to 4
  # levels, two rows otherwise
  n_lev  <- length(levels)
  n_row  <- if (n_lev > 4) 2 else 1
  n_col  <- ceiling(n_lev / n_row)
  col_w  <- n_contr / n_col
  greys  <- setNames(grDevices::colorRampPalette(c("grey20", "grey55", "grey88"))(n_lev), levels)
  lev_df <- tibble(level = key_order, idx = seq_len(n_lev) - 1,
                   row = idx %/% n_col, col = idx %% n_col,
                   x   = 0.5 + col * col_w + 0.12,
                   y_t = if (n_row == 1) -top * 1.38 else -top * (1.28 + 0.2 * row),
                   fill = unname(greys[key_order]))
  sw_w   <- 0.12

  ggplot(seg) +
    geom_rect(data = tint, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
              fill = tint$fill, inherit.aes = FALSE) +
    geom_rect(data = filter(seg, n > 0),   # empty segments would draw stray outlines
              aes(xmin = x - hw, xmax = x + hw, ymin = ymin, ymax = ymax, fill = fill_key),
              colour = "white", linewidth = 0.15) +
    geom_hline(yintercept = 0, linewidth = FIG$line, colour = "black") +
    geom_text(data = totals, aes(x = x, y = label_y, label = total,
                                 vjust = if_else(sgn > 0, 0, 1)),
              size = total_size, fontface = "bold") +
    # tissue names over one contrast slot
    annotate("text", x = tissue_slot + c(-0.24, 0.24), y = from_t(top * 1.30),
             label = TISSUES, colour = unname(tissue_colors[TISSUES]),
             size = FIG$small_label, fontface = "bold") +
    # Up / Down key
    annotate("rect", xmin = sw_x - 0.05, xmax = sw_x + 0.05,
             ymin = from_t(to_t(dir_df$y) - sw_h), ymax = from_t(to_t(dir_df$y) + sw_h),
             fill = dir_df$fill) +
    annotate("text", x = txt_x, y = dir_df$y, label = dir_df$direction, hjust = txt_h,
             size = FIG$small_label, fontface = "bold") +
    # grayscale shade key
    annotate("rect", xmin = lev_df$x, xmax = lev_df$x + sw_w,
             ymin = from_t(lev_df$y_t - sw_h), ymax = from_t(lev_df$y_t + sw_h),
             fill = lev_df$fill) +
    annotate("text", x = lev_df$x + sw_w + 0.05, y = from_t(lev_df$y_t), label = lev_df$level,
             hjust = 0, size = FIG$small_label, fontface = "bold") +
    scale_fill_manual(values = fill_values, guide = "none") +
    scale_x_continuous(breaks = seq_len(n_contr), labels = unname(CONTRAST_SHORT[gsea_comps]),
                       limits = c(0.5, n_contr + 0.5), expand = c(0, 0)) +
    scale_y_continuous(trans = y_scale_trans,
                       limits = from_t(c(y_lo, y_hi)), expand = c(0, 0),
                       labels = function(b) comma(abs(b)),
                       breaks = function(lims) {
                         b <- if (sq) sign(pretty(to_t(c(-y_lim, y_lim)), n = 4)) *
                                      pretty(to_t(c(-y_lim, y_lim)), n = 4)^2
                              else pretty(c(-y_lim, y_lim), n = 4)
                         b <- unique(round(b))
                         b[abs(b) <= y_lim * 1.08]   # no ticks in the key bands
                       }) +
    labs(x = NULL, y = y_title) +
    theme_pub() +
    theme(panel.grid.major.x = element_blank(),
          panel.grid.minor   = element_blank(),
          axis.text.x        = element_text(face = "bold", colour = "black"))
}

dap_counts <- build_dap_counts()
p_da <- make_diverging_plot(dodge_segments(dap_counts, "threshold", THRESH_X), fill_map(TIERS),
                            "DAPs (n)", levels = TIERS, key_order = THRESH_X,
                            dir_key = "right", tissue_slot = 1, total_size = FIG$dodge_label)

path_dir <- build_pathway_direction()
p_gsea <- make_diverging_plot(stack_segments(path_dir, "database"), fill_map(unname(db_slots)),
                              "Significant pathways (n)", levels = unname(db_slots),
                              dir_key = "left", tissue_slot = length(gsea_comps))

# --- 4: Panel D -- contrast overlap (UpSet) ---------------------------------------------
# Intersection logic shared by the plot and the Section 7 export
get_upset_components <- function(tissue) {
  results   <- limma_results[[tissue]]
  CONTRASTS <- names(results)

  sig_sets <- list()
  dir_map  <- list()
  for (ctr in CONTRASTS) {
    df     <- results[[ctr]]
    is_sig <- !is.na(df$Pi.Val) & df$Pi.Val < pi_thresh
    sig_sets[[ctr]] <- df$uniprot[is_sig]
    dir_map[[ctr]]  <- setNames(ifelse(df$logFC[is_sig] > 0, "Up", "Down"), df$uniprot[is_sig])
  }

  comb_grid <- expand.grid(Cancer = c(TRUE, FALSE), Residual = c(TRUE, FALSE),
                           Training = c(TRUE, FALSE)) |>
    filter(rowSums(across(everything())) > 0)

  intersection_data <- bind_rows(lapply(seq_len(nrow(comb_grid)), function(i) {
    in_sets  <- CONTRASTS[which(as.logical(comb_grid[i, ]))]
    out_sets <- CONTRASTS[which(!as.logical(comb_grid[i, ]))]
    members  <- Reduce(intersect, sig_sets[in_sets])
    if (length(out_sets) > 0)
      members <- setdiff(members, unique(na.omit(unlist(sig_sets[out_sets]))))
    if (length(members) == 0) return(NULL)
    dirs <- sapply(members, function(prot) {
      d <- sapply(in_sets, \(ctr) dir_map[[ctr]][prot])
      d <- d[!is.na(d)]
      if (all(d == "Up")) "Up" else if (all(d == "Down")) "Down" else "Mixed"
    })
    tibble(in_sets = list(in_sets), degree = length(in_sets),
           up = sum(dirs == "Up"), down = sum(dirs == "Down"), mixed = sum(dirs == "Mixed"),
           total = length(members),
           members = list(unname(members)), directions = list(unname(dirs)))
  })) |>
    filter(total > 0) |>
    arrange(desc(total)) |>
    mutate(x = row_number())

  # protein-level table: one row per (intersection, protein)
  members_long <- intersection_data |>
    dplyr::select(x, in_sets, members, directions) |>
    mutate(uniprot = members, direction = directions) |>
    dplyr::select(-members, -directions) |>
    unnest(c(uniprot, direction))

  bar_long <- intersection_data |>
    mutate(mixed_only = up == 0 & down == 0 & mixed > 0) |>
    dplyr::select(x, up, down, mixed_only, total) |>
    pivot_longer(c(up, down), names_to = "direction", values_to = "count") |>
    mutate(direction = factor(str_to_title(direction), levels = c("Down", "Up")),
           count     = ifelse(mixed_only, 0L, count))

  mixed_bar <- intersection_data |>
    filter(up == 0 & down == 0 & mixed > 0) |>
    dplyr::select(x, total)

  dot_df <- intersection_data |>
    dplyr::select(x, in_sets) |>
    mutate(set = map(in_sets, \(s) tibble(set = CONTRASTS, active = CONTRASTS %in% s))) |>
    unnest(set) |>
    mutate(set_label = factor(SET_LABELS[set], levels = rev(unname(SET_LABELS))),
           ynum      = as.numeric(set_label))

  seg_df <- dot_df |>
    filter(active) |>
    group_by(x) |>
    filter(n() > 1) |>
    summarise(ymin = min(ynum), ymax = max(ynum), .groups = "drop")

  list(intersection_data = intersection_data, bar_long = bar_long,
       mixed_bar = mixed_bar, dot_df = dot_df, seg_df = seg_df,
       members_long = members_long, CONTRASTS = CONTRASTS)
}

upset_m <- get_upset_components("muscle")
upset_p <- get_upset_components("plasma")

# Muscle and plasma intersections side by side on one x axis
make_combined_upset <- function(m, p) {
  offset <- max(m$intersection_data$x)
  shift_x <- function(df) if (nrow(df) > 0) df |> mutate(x = x + offset) else df
  p[c("intersection_data", "bar_long", "dot_df", "seg_df", "mixed_bar")] <-
    lapply(p[c("intersection_data", "bar_long", "dot_df", "seg_df", "mixed_bar")], shift_x)

  bar_all       <- bind_rows(m$bar_long  |> mutate(source = "Muscle"), p$bar_long  |> mutate(source = "Plasma"))
  mixed_bar_all <- bind_rows(m$mixed_bar |> mutate(source = "Muscle"), p$mixed_bar |> mutate(source = "Plasma"))
  dot_all <- bind_rows(m$dot_df, p$dot_df)
  seg_all <- bind_rows(m$seg_df, p$seg_df)

  y_max <- ceiling(max(c(bar_all$count, mixed_bar_all$total), na.rm = TRUE) * 1.15 / 10) * 10

  bg_df <- tibble(xmin  = c(0.5, offset + 0.5),
                  xmax  = c(offset + 0.5, max(bar_all$x) + 0.5),
                  color = unname(BG_COLORS[TISSUES]))

  n_dirs    <- 2
  bar_width <- 0.7 / n_dirs
  text_df <- bar_all |>
    filter(count > 0) |>
    group_by(x) |>
    mutate(rank  = as.integer(direction),
           x_pos = x + (rank - (n_dirs + 1) / 2) * bar_width,
           y_pos = count + y_max * 0.02) |>
    ungroup()

  p_bars <- ggplot(bar_all, aes(x = x, y = count, fill = direction)) +
    geom_rect(data = bg_df, aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = Inf),
              fill = bg_df$color, inherit.aes = FALSE) +
    geom_vline(xintercept = offset + 0.5, linewidth = FIG$line * 1.5, color = "grey40") +
    geom_col(position = position_dodge(width = 0.7), width = 0.6) +
    {if (nrow(mixed_bar_all) > 0) list(
      geom_col(data = mixed_bar_all, aes(x = x, y = total, fill = "Mixed"),
               width = 0.6, inherit.aes = FALSE),
      geom_text(data = mixed_bar_all, aes(x = x, y = total + y_max * 0.02, label = total),
                vjust = 0, size = FIG$small_label, fontface = "bold", inherit.aes = FALSE)
    )} +
    geom_text(data = text_df, aes(x = x_pos, y = y_pos, label = count),
              size = FIG$small_label, vjust = 0, fontface = "bold", inherit.aes = FALSE) +
    scale_fill_manual(values = DIR_COLORS, breaks = c("Up", "Down", "Mixed")) +
    scale_x_continuous(expand = expansion(add = 0.5)) +
    scale_y_continuous(limits = c(0, y_max), expand = expansion(mult = c(0, 0)),
                       breaks = int_breaks) +
    labs(y = "Intersection size", x = NULL, fill = NULL) +
    theme_pub() +
    theme(axis.text.x          = element_blank(),
          axis.line.x          = element_blank(),
          panel.grid.major.x   = element_blank(),
          # legend: vertical, no background box, overlaid top-right of the bars
          legend.direction     = "vertical",
          legend.position      = c(0.93, 0.97),
          legend.justification = c(1, 1),
          legend.background    = element_blank(),
          legend.key           = element_blank(),
          legend.key.size      = unit(0.6, "lines"),
          legend.text          = element_text(size = FIG_PUB$small_size),
          plot.margin          = margin(3, 4, 0, 3))

  n_sets <- length(m$CONTRASTS)
  p_dots <- ggplot() +
    geom_rect(data = bg_df, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
              fill = bg_df$color, inherit.aes = FALSE) +
    geom_vline(xintercept = offset + 0.5, linewidth = FIG$line * 1.5, color = "grey40") +
    geom_segment(data = seg_all, aes(x = x, xend = x, y = ymin, yend = ymax),
                 linewidth = 0.5, color = "grey25") +
    geom_point(data = filter(dot_all, !active), aes(x = x, y = ynum), color = "grey80", size = FIG$dot_size) +
    geom_point(data = filter(dot_all, active),  aes(x = x, y = ynum), color = "grey15", size = FIG$dot_size) +
    annotate("text", x = (offset + 0.5) / 2, y = 0.2, label = "Muscle",
             fontface = "bold", size = FIG$title_size / .pt,
             color = tissue_colors["Muscle"], hjust = 0.5, vjust = 0.5) +
    annotate("text", x = (offset + 0.5 + max(bar_all$x) + 0.5) / 2, y = 0.2, label = "Plasma",
             fontface = "bold", size = FIG$title_size / .pt,
             color = tissue_colors["Plasma"], hjust = 0.5, vjust = 0.5) +
    scale_x_continuous(expand = expansion(add = 0.5)) +
    # dot rows run bottom-up as Training, Residual, Cancer (reverse of SET_LABELS)
    scale_y_continuous(breaks = seq_len(n_sets),
                       labels = rev(unname(CONTRAST_SHORT[names(SET_LABELS)])),
                       expand = expansion(add = c(1.05, 0.4))) +   # bottom band for the tissue names
    labs(x = NULL, y = NULL) +
    theme_pub() +
    theme(axis.text.x  = element_blank(),
          axis.text.y  = element_text(size = FIG$base_size, face = "bold"),
          axis.title.y = element_blank(),
          axis.ticks   = element_blank(),
          axis.line    = element_blank(),
          panel.grid   = element_blank(),
          plot.margin  = margin(0, 4, 4, 3))

  (p_bars / p_dots) + plot_layout(heights = c(0.64, 0.36))
}

p_upset <- make_combined_upset(upset_m, upset_p)

# --- 5: Panel E -- within-group CV ---------------------------------------------------
build_cv_data <- function(data, annot, meta) {
  group_map <- bind_rows(
    meta %>% filter(cancer == "CTL")         %>% mutate(group = "CTL"),
    meta %>% filter(cancer_time == "CRC_T1") %>% mutate(group = "CRC"),
    meta %>% filter(cancer_time == "CRC_T2") %>% mutate(group = "CRC+RET")
  ) %>%
    dplyr::select(sample_id, group) %>%
    filter(!is.na(group))

  rn   <- rownames(data)
  data <- as.data.frame(base::apply(data, 2, as.numeric))
  rownames(data) <- rn

  data %>%
    rownames_to_column("uniprot_id") %>%
    left_join(annot %>% dplyr::select(uniprot_id, gene), by = "uniprot_id") %>%
    filter(!is.na(gene)) %>%
    dplyr::select(gene, any_of(group_map$sample_id)) %>%
    pivot_longer(-gene, names_to = "sample_id", values_to = "intensity") %>%
    left_join(group_map, by = "sample_id", relationship = "many-to-many") %>%
    filter(!is.na(group), !is.na(intensity)) %>%
    group_by(gene, group) %>%
    summarise(mean_int = mean(intensity, na.rm = TRUE),
              sd_int   = sd(intensity,   na.rm = TRUE),
              n        = sum(!is.na(intensity)),
              cv       = (sd_int / mean_int) * 100,
              .groups  = "drop") %>%
    filter(mean_int > 0, n >= 3)
}

cv_df_m <- build_cv_data(norm_m$data, norm_m$annotation, norm_m$metadata) %>% filter(group %in% CRCvCTL_GROUPS)
cv_df_p <- build_cv_data(norm_p$data, norm_p$annotation, norm_p$metadata) %>% filter(group %in% CRCvCTL_GROUPS)

# Bootstrap median CV with 95% CI
bootstrap_median_cv <- function(cv_df, groups, n_boot = 2000, seed = 42) {
  set.seed(seed)
  bind_rows(lapply(groups, function(grp) {
    vals <- cv_df$cv[cv_df$group == grp]
    vals <- vals[!is.na(vals)]
    boot_medians <- replicate(n_boot, median(sample(vals, replace = TRUE)))
    tibble(group = grp, median = median(vals),
           ci_lo = quantile(boot_medians, 0.025), ci_hi = quantile(boot_medians, 0.975),
           n = length(vals))
  }))
}

boot_m <- bootstrap_median_cv(cv_df_m, CRCvCTL_GROUPS)
boot_p <- bootstrap_median_cv(cv_df_p, CRCvCTL_GROUPS)

# Brown-Forsythe test of equal CV spread across groups (for methods reporting)
bf_test <- function(cv_df) car::leveneTest(cv ~ factor(group, levels = CRCvCTL_GROUPS),
                                           data = cv_df, center = median)
bf_m <- bf_test(cv_df_m)
bf_p <- bf_test(cv_df_p)

for (tissue in TISSUES) {
  boot <- if (tissue == "Muscle") boot_m else boot_p
  bf   <- if (tissue == "Muscle") bf_m   else bf_p
  cat(sprintf("\n%s -- bootstrap median CV (95%% CI):\n", tissue)); print(boot)
  pval <- bf$`Pr(>F)`[1]
  cat(sprintf("%s Brown-Forsythe: F = %.2f, %s\n", tissue, bf$`F value`[1],
              if (pval < 0.001) "p < 0.001" else sprintf("p = %.3f", pval)))
}

build_cv_plot <- function(cv_df, boot, tissue) {
  df <- cv_df |> mutate(group = factor(group, levels = CRCvCTL_GROUPS))
  boot <- boot |>
    mutate(group = factor(group, levels = CRCvCTL_GROUPS),
           label_y = max(df$cv, na.rm = TRUE) * 1.12,   # clear of the untrimmed violin tails
           label_txt = sprintf("%.1f [%.1f–%.1f]", median, ci_lo, ci_hi))
  ggplot(df, aes(x = group, y = cv)) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf, fill = BG_COLORS[[tissue]]) +
    geom_violin(aes(fill = group), alpha = 0.8, linewidth = FIG$line, trim = FALSE) +
    geom_boxplot(aes(fill = group), width = 0.12, linewidth = FIG$line,
                 outlier.shape = NA, colour = colors$gray_dark) +
    geom_errorbar(data = boot, aes(x = group, ymin = ci_lo, ymax = ci_hi),
                  inherit.aes = FALSE, width = 0.15, linewidth = 0.5, colour = colors$black) +
    geom_point(data = boot, aes(x = group, y = median), inherit.aes = FALSE,
               shape = 18, size = 2, colour = colors$black) +
    geom_text(data = boot, aes(x = group, y = label_y, label = label_txt),
              inherit.aes = FALSE, vjust = 0, size = FIG$small_label, fontface = "bold") +
    scale_fill_manual(values = GROUP_COLOURS_LIGHT, guide = "none") +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.2)),
                       breaks = breaks_pretty(n = 4)) +
    labs(x = NULL, y = "CV (%)", title = tissue) +
    theme_pub() + tissue_title(tissue)
}

p_cv <- build_cv_plot(cv_df_m, boot_m, "Muscle") / build_cv_plot(cv_df_p, boot_p, "Plasma")

# --- 6: Assemble & save ---------------------------------------------------------------
# Each panel gets a title strip (fig_with_title, 00_theme.R): title and
# subtitle start at the panel's axis line, letter to the left of it.
with_title <- function(p, key, width_in, height_in)
  fig_with_title(p, key, PANEL_TITLES[[key]][1], PANEL_TITLES[[key]][2],
                 width_in = width_in, height_in = height_in)

wt  <- FIG$widths_top
rh  <- FIG$row_heights
w_E <- FIG$width - FIG$w_D
panel_w <- c(A = wt[1], B = wt[2], C = wt[3], D = FIG$w_D, E = w_E)
panel_h <- c(A = rh[1], B = rh[1], C = rh[1], D = rh[2], E = rh[2])

panels <- list(
  A = with_title(p_protein_counts, "A", panel_w[["A"]], panel_h[["A"]]),
  B = with_title(p_da,             "B", panel_w[["B"]], panel_h[["B"]]),
  C = with_title(p_gsea,           "C", panel_w[["C"]], panel_h[["C"]]),
  D = with_title(p_upset,          "D", panel_w[["D"]], panel_h[["D"]]),
  E = with_title(p_cv,             "E", panel_w[["E"]], panel_h[["E"]])
)

row1 <- plot_grid(panels$A, panels$B, panels$C, nrow = 1, rel_widths = wt)
row2 <- plot_grid(panels$D, panels$E, nrow = 1, rel_widths = c(FIG$w_D, w_E))
fig_01 <- plot_grid(row1, row2, ncol = 1, rel_heights = rh)

save_fig <- function(plot, stem, w, h, ...) fig_save(plot, file.path(config$fig_dir, stem), w, h, ...)

save_fig(fig_01, config$out_stem, FIG$width, sum(rh))   # + fig_01_legend_notes.txt

# Single panels at the same physical size as in the composite
# (working files, not submitted: check = FALSE skips the journal checks)
iwalk(panels, function(p, key)
  save_fig(p, paste0(config$out_stem, "_", key), panel_w[[key]], panel_h[[key]], check = FALSE))

# --- 7: Companion workbook -----------------------------------------------------------
# The numbers behind each panel (summary sheets), plus identity-level sheets
# naming the proteins / pathways behind the counts in panels B-D.
to_wide <- function(df, level_col) {
  df |>
    mutate(across(c(tissue, comparison, direction, all_of(level_col)), as.character)) |>
    pivot_wider(names_from = all_of(level_col), values_from = n) |>
    mutate(total = rowSums(across(-c(tissue, comparison, direction))),
           comparison_label = unname(comp_labels[comparison])) |>
    relocate(comparison_label, .after = comparison) |>
    arrange(tissue, factor(comparison, levels = gsea_comps), direction)
}

# Panel B identity-level: every protein passing any threshold, with a flag per
# threshold (the bars count each threshold separately) and its strictest one
build_sig_proteins <- function(tissue) {
  imap_dfr(limma_results[[tissue]], function(df, comp) {
    df |>
      mutate(comparison = comp,
             comparison_label = unname(comp_labels[comp]),
             direction  = if_else(logFC > 0, "Up", "Down"),
             tier = case_when(adj.P.Val < adjp_thresh ~ TIERS[1],
                              Pi.Val    < pi_thresh   ~ TIERS[2],
                              P.Value   < thresh      ~ TIERS[3])) |>
      filter(!is.na(tier)) |>
      mutate(pass_p = P.Value < thresh, pass_pi = Pi.Val < pi_thresh,
             pass_fdr = adj.P.Val < adjp_thresh) |>
      dplyr::select(any_of(c("uniprot", "gene")), comparison, comparison_label, direction,
                    pass_p, pass_pi, pass_fdr, strictest = tier,
                    logFC, P.Value, adj.P.Val, Pi.Val)
  }) |>
    mutate(comparison = factor(comparison, levels = gsea_comps)) |>
    arrange(comparison, Pi.Val) |>
    mutate(comparison = as.character(comparison))
}

# Panel C identity-level: the significant pathways behind the counts
build_sig_pathways <- function(tissue_name) {
  significant_pathways() |>
    filter(tissue == tissue_name) |>
    mutate(comparison_label = unname(comp_labels[comparison]),
           comparison = factor(comparison, levels = gsea_comps)) |>
    dplyr::select(comparison, comparison_label, database, direction,
                  any_of(c("ID", "Description", "NES", "pvalue", "p.adjust", "setSize"))) |>
    arrange(comparison, database, p.adjust) |>
    mutate(comparison = as.character(comparison))
}

# Panel D: intersection sizes, and the proteins in each intersection
format_intersection <- function(u) {
  u$intersection_data |>
    mutate(contrasts = map_chr(in_sets, ~ paste(SET_LABELS[.x], collapse = " & "))) |>
    dplyr::select(contrasts, degree, up, down, mixed, total) |>
    arrange(desc(total))
}
format_intersection_proteins <- function(u, annot) {
  u$members_long |>
    mutate(contrasts = map_chr(in_sets, ~ paste(SET_LABELS[.x], collapse = " & "))) |>
    left_join(annot |> dplyr::select(uniprot_id, gene), by = c("uniprot" = "uniprot_id")) |>
    dplyr::select(contrasts, uniprot, gene, direction) |>
    arrange(contrasts, direction, gene)
}

sheet_data <- list(
  Panel_A_Protein_Counts     = total_df |> transmute(tissue = as.character(tissue), proteins_quantified = n),
  Panel_B_DAP_Counts         = to_wide(dap_counts, "threshold") |> dplyr::select(-total),
  Panel_B_Muscle_Proteins    = build_sig_proteins("muscle"),
  Panel_B_Plasma_Proteins    = build_sig_proteins("plasma"),
  Panel_C_Pathway_Direction  = to_wide(path_dir, "database"),
  Panel_C_Muscle_Pathways    = build_sig_pathways("Muscle"),
  Panel_C_Plasma_Pathways    = build_sig_pathways("Plasma"),
  Panel_D_Muscle             = format_intersection(upset_m),
  Panel_D_Plasma             = format_intersection(upset_p),
  Panel_D_Muscle_Proteins    = format_intersection_proteins(upset_m, norm_m$annotation),
  Panel_D_Plasma_Proteins    = format_intersection_proteins(upset_p, norm_p$annotation),
  Panel_E_Muscle             = cv_df_m |> dplyr::select(gene, group, mean_int, sd_int, n, cv),
  Panel_E_Plasma             = cv_df_p |> dplyr::select(gene, group, mean_int, sd_int, n, cv),
  Panel_E_Muscle_Bootstrap   = boot_m,
  Panel_E_Plasma_Bootstrap   = boot_p
)

readme_df <- tibble(
  Sheet = names(sheet_data),
  Description = c(
    "Panel A (Coverage): proteins in each tissue's limma results (the quantified universe).",
    "Panel B (Differential abundance): DAPs per tissue x contrast x direction (Up = logFC > 0) at each threshold -- p < 0.05, Pi < 0.05, FDR < 0.05. Each count includes every protein passing that threshold, so a protein can be counted under more than one.",
    "Panel B identity-level, Muscle: every protein passing at least one threshold -- contrast, direction, pass_p / pass_pi / pass_fdr, strictest threshold passed, logFC, p, FDR, Pi.",
    "Panel B identity-level, Plasma: same as Panel_B_Muscle_Proteins.",
    sprintf("Panel C (Pathway enrichment): significant GSEA pathways (FDR < 0.05) per tissue x contrast x direction (Up = NES > 0) by database. GSEA_COUNT_MODE = \"%s\" (%s).",
            GSEA_COUNT_MODE,
            if (GSEA_COUNT_MODE == "representative") "redundant near-duplicate pathways excluded, per the pooled greedy filter"
            else "every significant pathway counted, redundant or not"),
    "Panel C identity-level, Muscle: the significant pathways behind the counts -- contrast, database, direction (NES sign), ID, name, NES, p, FDR, set size. Same GSEA_COUNT_MODE filtering as the bars.",
    "Panel C identity-level, Plasma: same as Panel_C_Muscle_Pathways.",
    "Panel D (Contrast overlap, UpSet), Muscle: intersection sizes across the three contrasts (Pi < 0.05), split Up/Down/Mixed.",
    "Panel D (Contrast overlap, UpSet), Plasma: same as Panel_D_Muscle.",
    "Panel D identity-level, Muscle: the proteins in each intersection -- uniprot, gene, direction (Up/Down/Mixed across the contrasts defining it).",
    "Panel D identity-level, Plasma: same as Panel_D_Muscle_Proteins.",
    "Panel E (Within-group variability), Muscle: per-gene CV (%) within each group (CTL / CRC / CRC+RET), normalized data.",
    "Panel E (Within-group variability), Plasma: same as Panel_E_Muscle.",
    sprintf("Panel E bootstrap, Muscle: median CV and 95%% bootstrap CI per group (2,000 resamples). Brown-Forsythe F = %.2f, p = %.3g.",
            bf_m$`F value`[1], bf_m$`Pr(>F)`[1]),
    sprintf("Panel E bootstrap, Plasma: same as Panel_E_Muscle_Bootstrap. Brown-Forsythe F = %.2f, p = %.3g.",
            bf_p$`F value`[1], bf_p$`Pr(>F)`[1])
  )
) |>
  add_row(Sheet = "Generated", Description = paste("fig_01.R on", Sys.Date()))

wb <- openxlsx::createWorkbook()
openxlsx::addWorksheet(wb, "README")
openxlsx::writeData(wb, "README", readme_df)
openxlsx::setColWidths(wb, "README", cols = 1:2, widths = c(26, 110))
for (nm in names(sheet_data)) {
  openxlsx::addWorksheet(wb, nm)
  openxlsx::writeData(wb, nm, sheet_data[[nm]])
}
openxlsx::saveWorkbook(wb, file.path(config$data_dir, paste0(config$out_stem, "_data.xlsx")), overwrite = TRUE)

message("Done. Figure 1 written to ", file.path(config$fig_dir, paste0(config$out_stem, ".pdf")))

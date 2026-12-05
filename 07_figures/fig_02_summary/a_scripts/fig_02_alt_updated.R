# Fig 02 -- ALTERNATE layout (combined-tissue DAP and pathway panels)
#
# Same figure as fig_02_FINAL.R except panels B and C:
#   B  DAPs per contrast -- muscle and plasma bars side by side in ONE plot.
#      Up (red) above zero, Down (blue) below; each stack shaded by the
#      strictest significance tier a protein passes. The area behind each
#      tissue's bar is tinted in the tissue colour (as in panels D/E).
#   C  Significant GSEA pathways per contrast -- same layout; stacks shaded by
#      database, Up = NES > 0, Down = NES < 0.
# Layout: top row A | B | C, bottom row D | E.
# Panels A, D and E are taken unchanged from fig_02_FINAL.R, which is sourced
# with options(fig02.build_only = TRUE) so it builds its objects without
# re-writing the main figure or workbook.
#
# SIGNIFICANCE TIERS (panel B): the three thresholds are not nested -- a
# protein can pass Pi < 0.05 with p >= 0.05 when |logFC| > 1 -- so each
# protein is counted ONCE, in the strictest tier it passes:
#   FDR < 0.05  >  Pi < 0.05 (not FDR)  >  p < 0.05 only
# Bar height = proteins passing ANY of the three; darkest shade sits next to
# the zero line.
#
# Outputs: b_figures/fig_02_alt(.pdf/.png) + fig_02_alt_B / _C panels;
#          c_data/fig_02_alt_data.xlsx (panels B and C; A/D/E are in
#          fig_02_data.xlsx from the main script).

# --- 0: Setup / build shared panels ------------------------------------------
setwd(rprojroot::find_rstudio_root_file())
options(fig02.build_only = TRUE)
source("07_figures/fig_02_summary/a_scripts/fig_02_FINAL.R")
options(fig02.build_only = NULL)

alt_config <- list(
  out_stem    = "fig_02_alt",
  # "identity" = linear counts; "signed_sqrt" = square-root axis (both
  # directions) so plasma's small counts are visible next to muscle's
  y_trans     = "identity",
  row_heights = c(2.5, 2.5),       # in -- rows: A+B+C, D+E (incl. title strips)
  widths_top  = c(1.15, 2.7, 3.15), # in -- A, B, C (sum = FIG$width)
  bar_width   = 0.36,               # per-tissue bar width (contrast spacing = 1)
  tissue_gap  = 0.3                 # half-distance between the muscle and plasma bars
)

# Short contrast names for the plot axes (B, C, D); exports keep the full names
CONTRAST_SHORT <- c(Cancer = "Surv.", Residual = "Res.", Training = "Tr. (CRC)")

# Panel titles / subtitles
PANEL_TITLES <- list(
  A = c("Coverage",                 "Proteins quantified"),
  B = c("Differential abundance",   "DAPs per contrast; shade = strictest threshold passed"),
  C = c("Pathway enrichment",       "GSEA, non-redundant pathways, FDR < 0.05"),
  D = c("Contrast overlap",         "\u03a0 < 0.05 DAPs shared between contrasts"),
  E = c("Within-group variability", "Per-protein CV, median [95% CI]")
)

TIERS <- c("FDR < 0.05", "\u03a0 < 0.05", "p < 0.05")   # strictest -> least strict
TISSUES <- c("Muscle", "Plasma")

DIRECTIONS <- c("Up", "Down")

# Shades per direction (Up = red, Down = blue), dark (strictest tier /
# first database) -> light
direction_ramp <- function(direction, n) {
  base <- if (direction == "Up") c(pc("red", "dark"), pc("red"), pc("red", "light"))     # pc(): VIVID switch in fig_02_FINAL.R
          else                   c(pc("blue", "dark"), pc("blue"), pc("blue", "light"))
  grDevices::colorRampPalette(base)(n)
}
direction_text <- c(Up = pc("red", "dark"), Down = pc("blue", "dark"))

signed_sqrt_trans <- scales::trans_new(
  "signed_sqrt",
  transform = function(x) sign(x) * sqrt(abs(x)),
  inverse   = function(x) sign(x) * x^2
)

# --- 1: Data prep -------------------------------------------------------------
# Panel B: one row per tissue x contrast x direction x tier
build_dap_tiers <- function() {
  imap_dfr(limma_results, function(res, tissue) {
    imap_dfr(res, function(df, comp) {
      df |>
        transmute(
          tier = case_when(
            adj.P.Val < adjp_thresh ~ TIERS[1],
            Pi.Val    < pi_thresh   ~ TIERS[2],
            P.Value   < thresh      ~ TIERS[3]
          ),
          direction = if_else(logFC > 0, "Up", "Down")
        ) |>
        filter(!is.na(tier)) |>
        count(tier, direction, name = "n") |>
        mutate(tissue = str_to_title(tissue), comparison = comp)
    })
  }) |>
    complete(tissue = TISSUES, comparison = gsea_comps, direction = c("Up", "Down"),
             tier = TIERS, fill = list(n = 0L)) |>
    mutate(tissue     = factor(tissue, levels = TISSUES),
           comparison = factor(comparison, levels = gsea_comps),
           direction  = factor(direction, levels = c("Up", "Down")),
           tier       = factor(tier, levels = TIERS))
}

# Panel C: one row per tissue x contrast x direction x database (same
# GSEA_COUNT_MODE filtering as the main figure)
build_pathway_direction <- function() {
  base <- gsea_supp_full |> filter(comparison %in% gsea_comps, significant)
  if (GSEA_COUNT_MODE == "representative") {
    base <- base |> semi_join(representative_lookup, by = c("tissue", "database", "ID"))
  }
  base |>
    mutate(tissue = as.character(tissue), database = as.character(database),
           direction = if_else(NES > 0, "Up", "Down")) |>
    count(tissue, comparison, direction, database, name = "n") |>
    complete(tissue = TISSUES, comparison = gsea_comps, direction = c("Up", "Down"),
             database = unname(db_slots), fill = list(n = 0L)) |>
    mutate(tissue     = factor(tissue, levels = TISSUES),
           comparison = factor(comparison, levels = gsea_comps),
           direction  = factor(direction, levels = c("Up", "Down")),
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
                  if_else(tissue == "Muscle", -alt_config$tissue_gap, alt_config$tissue_gap),
           fill_key = paste(direction, .data[[level_col]], sep = "|")) |>
    ungroup()
}

bar_totals <- function(seg) {
  seg |>
    group_by(tissue, comparison, direction, x, sgn) |>
    summarise(total = sum(n), .groups = "drop")
}

# --- 2: Plot builders ---------------------------------------------------------
# Legends are drawn inside the plot to save space:
#   * Up / Down colour key in one top corner (dir_key = "right" / "left")
#   * shade key (tiers or databases) in grayscale along the bottom
#   * tissue names over one contrast's tinted halves (tissue_slot), so the
#     muscle / plasma backgrounds are identified without a separate legend
# Positions are set in transformed y units (to_t / from_t) so they hold for
# both the linear and square-root axes.
make_diverging_plot <- function(seg, fill_values, y_title, levels,
                                dir_key = "right", tissue_slot = 1) {
  totals <- bar_totals(seg)
  y_lim  <- max(abs(c(seg$ymin, seg$ymax)), 1)
  w      <- alt_config$bar_width / 2
  sq     <- alt_config$y_trans == "signed_sqrt"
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
  key_y   <- from_t(c(Up = top * 1.30, Down = top * 1.15))
  sw_h    <- 0.06 * top
  dir_df  <- tibble(direction = DIRECTIONS,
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
  lev_df <- tibble(level = levels, idx = seq_len(n_lev) - 1,
                   row = idx %/% n_col, col = idx %% n_col,
                   x   = 0.5 + col * col_w + 0.12,
                   y_t = if (n_row == 1) -top * 1.38 else -top * (1.28 + 0.2 * row),
                   fill = grDevices::colorRampPalette(c("grey20", "grey55", "grey88"))(n_lev))
  sw_w   <- 0.12

  ggplot(seg) +
    geom_rect(data = tint, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
              fill = tint$fill, inherit.aes = FALSE) +
    geom_rect(data = filter(seg, n > 0),   # empty segments would draw stray outlines
              aes(xmin = x - w, xmax = x + w, ymin = ymin, ymax = ymax, fill = fill_key),
              colour = "white", linewidth = 0.15) +
    geom_hline(yintercept = 0, linewidth = FIG$line, colour = "black") +
    geom_text(data = totals, aes(x = x, y = label_y, label = total,
                                 vjust = if_else(sgn > 0, 0, 1)),
              size = FIG$small_label, fontface = "bold") +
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
          panel.grid.minor   = element_blank())
}

fill_map <- function(levels) {
  unlist(lapply(DIRECTIONS, function(d)
    setNames(direction_ramp(d, length(levels)), paste(d, levels, sep = "|"))))
}

# --- 3: Panels B and C ---------------------------------------------------------
dap_tiers   <- build_dap_tiers()
dap_seg     <- stack_segments(dap_tiers, "tier")
dap_fills   <- fill_map(TIERS)

p_da_alt <- make_diverging_plot(dap_seg, dap_fills, "DAPs (n)", levels = TIERS,
                                dir_key = "right", tissue_slot = 1)

path_dir    <- build_pathway_direction()
path_seg    <- stack_segments(path_dir, "database")
path_levels <- unname(db_slots)
path_fills  <- fill_map(path_levels)

p_gsea_alt <- make_diverging_plot(path_seg, path_fills, "Significant pathways (n)",
                                  levels = path_levels,
                                  dir_key = "left", tissue_slot = length(gsea_comps))

# --- 3b: Panel A / D tweaks for this version (main figure unchanged) ---------
p_protein_counts_alt <- p_protein_counts +
  theme(axis.text.x = element_text(face = "bold", colour = "black"))

# UpSet legend: vertical, no background box, overlaid top-right of the bars
p_upset_alt <- p_upset_c
p_upset_alt[[1]] <- p_upset_alt[[1]] +
  theme(legend.direction  = "vertical",
        legend.position   = c(0.93, 0.97),
        legend.justification = c(1, 1),
        legend.background = element_blank(),
        legend.key        = element_blank(),
        legend.key.size   = unit(0.6, "lines"),
        legend.text       = element_text(size = FIG_PUB$small_size))
# UpSet set labels -> short contrast names (dot rows run bottom-up as
# Training, Residual, Cancer -- the reverse of SET_LABELS)
p_upset_alt[[2]] <- p_upset_alt[[2]] +
  scale_y_continuous(breaks = seq_along(SET_LABELS),
                     labels = rev(unname(CONTRAST_SHORT[names(SET_LABELS)])),
                     expand = expansion(add = 0.4))

# Titles: each panel gets a title strip (fig_with_title, 00_theme.R) -- title
# and subtitle start at the panel's axis line, letter to the left of it.
with_title <- function(p, key, width_in, height_in)
  fig_with_title(p, key, PANEL_TITLES[[key]][1], PANEL_TITLES[[key]][2],
                 width_in = width_in, height_in = height_in)

# --- 4: Assemble & Save --------------------------------------------------------
w_E <- FIG$width - FIG$w_D
wt  <- alt_config$widths_top

rh <- alt_config$row_heights
row1 <- plot_grid(with_title(p_protein_counts_alt, "A", wt[1], rh[1]),
                  with_title(p_da_alt,             "B", wt[2], rh[1]),
                  with_title(p_gsea_alt,           "C", wt[3], rh[1]),
                  nrow = 1, rel_widths = wt)
row2 <- plot_grid(with_title(p_upset_alt,        "D", FIG$w_D, rh[2]),
                  with_title(p_cv_plot_combined, "E", w_E,     rh[2]),
                  rel_widths = c(FIG$w_D, w_E))
f2_alt <- plot_grid(row1, row2, ncol = 1, rel_heights = alt_config$row_heights)

save_fig_alt <- function(plot, stem, w, h, ...) fig_save(plot, file.path(config$fig_dir, stem), w, h, ...)

save_fig_alt(f2_alt,     alt_config$out_stem,                FIG$width, sum(alt_config$row_heights))
save_fig_alt(with_title(p_da_alt,   "B", wt[2], rh[1]), paste0(alt_config$out_stem, "_B"), wt[2], rh[1], check = FALSE)
save_fig_alt(with_title(p_gsea_alt, "C", wt[3], rh[1]), paste0(alt_config$out_stem, "_C"), wt[3], rh[1], check = FALSE)

# --- 5: Excel export (panels B and C) -----------------------------------------
to_wide <- function(df, level_col) {
  df |>
    mutate(across(c(tissue, comparison, direction, all_of(level_col)), as.character)) |>
    pivot_wider(names_from = all_of(level_col), values_from = n) |>
    mutate(total = rowSums(across(-c(tissue, comparison, direction))),
           comparison_label = unname(comp_labels[comparison])) |>
    relocate(comparison_label, .after = comparison) |>
    arrange(tissue, factor(comparison, levels = gsea_comps), direction)
}

write_xlsx_alt <- list(
  README = tibble(Note = c(
    "Panel B: DAPs per tissue x contrast x direction (Up = logFC > 0), each protein counted once in the strictest tier it passes: FDR < 0.05, then Pi < 0.05 (not FDR), then p < 0.05 only. total = proteins passing any of the three.",
    sprintf("Panel C: significant GSEA pathways per tissue x contrast x direction (Up = NES > 0) by database. GSEA_COUNT_MODE = \"%s\".", GSEA_COUNT_MODE),
    "Panels A, D and E are identical to fig_02 -- see fig_02_data.xlsx.",
    paste("Generated by fig_02_alt.R on", Sys.Date())
  )),
  Panel_B_DAP_Tiers         = to_wide(dap_tiers, "tier"),
  Panel_C_Pathway_Direction = to_wide(path_dir, "database")
)

wb_alt <- openxlsx::createWorkbook()
for (nm in names(write_xlsx_alt)) {
  openxlsx::addWorksheet(wb_alt, nm)
  openxlsx::writeData(wb_alt, nm, write_xlsx_alt[[nm]])
}
openxlsx::saveWorkbook(wb_alt, file.path(config$data_dir, paste0(alt_config$out_stem, "_data.xlsx")),
                       overwrite = TRUE)

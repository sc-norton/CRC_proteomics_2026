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
  row_heights = c(3.3, 3.4),        # in -- rows: A+B+C, D+E
  widths_top  = c(1.15, 2.7, 3.15), # in -- A, B, C (sum = FIG$width)
  bar_width   = 0.36,               # per-tissue bar width (contrast spacing = 1)
  tissue_gap  = 0.2                 # half-distance between the muscle and plasma bars
)

TIERS <- c("FDR < 0.05", "Π < 0.05", "p < 0.05")   # strictest -> least strict
TISSUES <- c("Muscle", "Plasma")

DIRECTIONS <- c("Up", "Down")

# Shades per direction (Up = red, Down = blue), dark (strictest tier /
# first database) -> light
direction_ramp <- function(direction, n) {
  base <- if (direction == "Up") c(colors$red_dark, colors$red, colors$red_light)
          else                   c(colors$blue_dark, colors$blue, colors$blue_light)
  grDevices::colorRampPalette(base)(n)
}
direction_text <- c(Up = colors$red_dark, Down = colors$blue_dark)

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
make_diverging_plot <- function(seg, fill_values, y_title) {
  totals <- bar_totals(seg)
  y_lim  <- max(abs(c(seg$ymin, seg$ymax)), 1)
  pad    <- if (alt_config$y_trans == "signed_sqrt") 0.06 * sqrt(y_lim) else 0.04 * y_lim
  w      <- alt_config$bar_width / 2
  y_scale_trans <- if (alt_config$y_trans == "signed_sqrt") signed_sqrt_trans else "identity"
  # label position: nudge in transformed units, then back-transform
  to_t   <- function(v) if (alt_config$y_trans == "signed_sqrt") sign(v) * sqrt(abs(v)) else v
  from_t <- function(v) if (alt_config$y_trans == "signed_sqrt") sign(v) * v^2 else v
  totals <- totals |>
    mutate(label_y = from_t(to_t(sgn * total) + sgn * pad))

  # tissue tint behind each tissue's bar: left half of each contrast slot =
  # muscle, right half = plasma, with a thin white gap between slots
  tint <- expand_grid(comparison = seq_along(gsea_comps), tissue = TISSUES) |>
    mutate(xmin = comparison + if_else(tissue == "Muscle", -0.48, 0),
           xmax = comparison + if_else(tissue == "Muscle", 0, 0.48),
           fill = unname(BG_COLORS[tissue]))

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
    annotate("text", x = 0.55, y = from_t(to_t(y_lim) * 1.08), label = "Up",
             hjust = 0, vjust = 1, size = FIG$base_size / .pt, fontface = "bold",
             colour = direction_text[["Up"]]) +
    annotate("text", x = 0.55, y = from_t(-to_t(y_lim) * 1.08), label = "Down",
             hjust = 0, vjust = 0, size = FIG$base_size / .pt, fontface = "bold",
             colour = direction_text[["Down"]]) +
    scale_fill_manual(values = fill_values, guide = "none") +
    scale_x_continuous(breaks = seq_along(gsea_comps), labels = comp_labels_wrap[gsea_comps],
                       limits = c(0.5, length(gsea_comps) + 0.5), expand = c(0, 0)) +
    scale_y_continuous(trans = y_scale_trans,
                       labels = function(b) comma(abs(b)),
                       breaks = function(lims) {
                         b <- if (alt_config$y_trans == "signed_sqrt")
                           sign(pretty(to_t(lims), n = 5)) * pretty(to_t(lims), n = 5)^2
                         else pretty(lims, n = 5)
                         unique(round(b))
                       },
                       expand = expansion(mult = 0.1)) +
    labs(x = NULL, y = y_title) +
    theme_pub() +
    theme(panel.grid.major.x = element_blank(),
          panel.grid.minor   = element_blank())
}

# Legend as its own small plot: column labels (shade levels), an Up row and a
# Down row of shades, and the tissue tint key on its own line underneath.
# angle > 0 tilts the column labels (needed for the 7 database names).
make_shade_legend <- function(levels, fill_values, angle = 0) {
  n_lev <- length(levels)
  key <- expand_grid(direction = factor(DIRECTIONS, levels = rev(DIRECTIONS)),
                     level     = factor(levels, levels = levels)) |>
    mutate(fill_key = paste(direction, level, sep = "|"),
           col = as.numeric(level), row = as.numeric(direction))
  tissue_x <- c(Muscle = 0.75, Plasma = 0.75 + (n_lev + 0.5) / 2)
  ggplot(key) +
    geom_tile(aes(x = col, y = row, fill = fill_key), width = 0.92, height = 0.8,
              colour = "white", linewidth = 0.15) +
    annotate("text", x = 0.4, y = c(2, 1), label = DIRECTIONS, hjust = 1,
             size = FIG$base_size / .pt, fontface = "bold", colour = direction_text[DIRECTIONS]) +
    annotate("text", x = seq_len(n_lev) - if (angle > 0) 0.3 else 0, y = 2.55,
             label = levels, angle = angle, hjust = if (angle > 0) 0 else 0.5, vjust = 0,
             size = FIG$small_label, fontface = "bold") +
    # tissue tint key
    annotate("tile", x = tissue_x, y = -0.05, width = 0.45, height = 0.7,
             fill = unname(BG_COLORS[TISSUES]), colour = colors$gray, linewidth = 0.15) +
    annotate("text", x = tissue_x + 0.35, y = -0.05, label = TISSUES,
             hjust = 0, size = FIG$small_label, fontface = "bold",
             colour = unname(tissue_colors[TISSUES])) +
    scale_fill_manual(values = fill_values, guide = "none") +
    coord_cartesian(xlim = c(-0.5, n_lev + 0.5), ylim = c(-0.45, 3.1), clip = "off") +
    theme_void() +
    theme(plot.margin = margin(if (angle > 0) 14 else 4, 4, 2, 4))
}

fill_map <- function(levels) {
  unlist(lapply(DIRECTIONS, function(d)
    setNames(direction_ramp(d, length(levels)), paste(d, levels, sep = "|"))))
}

# --- 3: Panels B and C ---------------------------------------------------------
dap_tiers   <- build_dap_tiers()
dap_seg     <- stack_segments(dap_tiers, "tier")
dap_fills   <- fill_map(TIERS)

p_da_alt <- make_diverging_plot(dap_seg, dap_fills, "DAPs (n)") /
  make_shade_legend(TIERS, dap_fills) +
  plot_layout(heights = c(1, 0.4))

path_dir    <- build_pathway_direction()
path_seg    <- stack_segments(path_dir, "database")
path_levels <- unname(db_slots)
path_fills  <- fill_map(path_levels)

p_gsea_alt <- make_diverging_plot(path_seg, path_fills, "Significant pathways (n)") /
  make_shade_legend(path_levels, path_fills, angle = 35) +
  plot_layout(heights = c(1, 0.4))

# --- 4: Assemble & Save --------------------------------------------------------
w_E <- FIG$width - FIG$w_D
wt  <- alt_config$widths_top

row1 <- plot_grid(p_protein_counts, p_da_alt, p_gsea_alt, labels = c("A", "B", "C"),
                  nrow = 1, rel_widths = wt, label_size = FIG$tag_size)
row2 <- plot_grid(p_upset_c, p_cv_plot_combined, labels = c("D", "E"),
                  rel_widths = c(FIG$w_D, w_E), label_size = FIG$tag_size)
f2_alt <- plot_grid(row1, row2, ncol = 1, rel_heights = alt_config$row_heights)

save_fig_alt <- function(plot, stem, w, h) {
  ggsave(file.path(config$fig_dir, paste0(stem, ".pdf")), plot,
         width = w, height = h, units = "in", device = cairo_pdf)
  ggsave(file.path(config$fig_dir, paste0(stem, ".png")), plot,
         width = w, height = h, units = "in", dpi = 600, bg = "white")
}

save_fig_alt(f2_alt,     alt_config$out_stem,                FIG$width, sum(alt_config$row_heights))
save_fig_alt(p_da_alt,   paste0(alt_config$out_stem, "_B"),  wt[2], alt_config$row_heights[1])
save_fig_alt(p_gsea_alt, paste0(alt_config$out_stem, "_C"),  wt[3], alt_config$row_heights[1])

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

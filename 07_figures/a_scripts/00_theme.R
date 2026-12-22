# =============================================================================
# 00_theme.R
# Shared color palette and ggplot theme for CRC_pro figures.
#
# Source this near the top of every figure script instead of redefining
# `colors` / `theme_cr()` locally:
#
#   source("07_figures/a_scripts/00_theme.R")
#
# Two layers:
#   * colors + theme_cr()  -- the original theme, used as-is by older scripts.
#   * Publication layer (bottom of this file) -- the print-size conventions
#     first used in Fig 6: FIG_PUB sizes, theme_fig(), title strips aligned to
#     each panel's data area, and fig_save(). New and reworked figures use it.
#
# Canonical defaults are base_size = 12, title_hjust = 0.5 (left over from
# the majority of existing figure scripts). Override either argument at a
# given call site (e.g. theme_cr(base_size = 9, title_hjust = 0)) for dense
# panels or left-aligned titles without touching this file.
#
# Figure-specific colors (e.g. a `tissue` or `trajectory` palette used by
# only one script) should stay local to that script, not live here.
#
# Each named hue has _light / _dark / _neon variants. _neon is a brighter,
# more saturated version of the same hue for use against dark backgrounds
# or when a color needs to visually pop (e.g. highlighting a single series).
# Note: brown_neon is a stretch — true "neon brown" isn't really a thing
# since neon implies high saturation/brightness that brown resists by
# definition. I used a vivid copper/amber as the closest approximation;
# swap it out if it doesn't read the way you want.
# =============================================================================
library(ggplot2)
colors <- list(
  red          = "#C0392B", red_light    = "#E6A19A", red_dark     = "#7B241C", red_neon    = "#FF3131",
  blue         = "#2471A3", blue_light   = "#A9CCE3", blue_dark    = "#154360", blue_neon   = "#1F51FF",
  green        = "#4E8B6F", green_light  = "#A9C9B8", green_dark   = "#2E5E4E", green_neon  = "#39FF14",
  pink         = "#D98C9C", pink_light   = "#F2C6CF", pink_dark    = "#A65C6B", pink_neon   = "#FF10F0",
  purple       = "#7B5EA7", purple_light = "#C5B4DD", purple_dark  = "#4A3A73", purple_neon = "#BC13FE",
  yellow       = "#D4A017", yellow_light = "#F1D77A", yellow_dark  = "#9A6F0A", yellow_neon = "#FFFF33",
  orange       = "#C4693A", orange_light = "#E5A07B", orange_dark  = "#8A4321", orange_neon = "#FF5F1F",
  aqua         = "#5DAFA3", aqua_light   = "#A9D6CF", aqua_dark    = "#3A7F76", aqua_neon   = "#0FF0FC",
  brown        = "#8C5A3C", brown_light  = "#C7A189", brown_dark   = "#5A3A28", brown_neon  = "#E8871E",
  # vivid set: saturated, colourblind-safe (blue = Okabe-Ito); *_vivid_dark ~ 30-35% darker,
  # *_vivid_light = 50% mix with white
  green_vivid  = "#00A36C", green_vivid_dark = "#006B47", green_vivid_light = "#80D1B6",
  blue_vivid   = "#0072B2", blue_vivid_dark  = "#004C80", blue_vivid_light  = "#80B9D9",
  red_vivid    = "#E03C31", red_vivid_dark   = "#A3201A", red_vivid_light   = "#F09E98",
  red_pale     = "#FADBD8", blue_pale    = "#D6EAF8",
  gray_light   = "#F5F5F5", gray         = "#9E9E9E", gray_dark    = "#4A4A4A",
  black        = "#000000", white        = "#FFFFFF",
  auburn       = c(navy = "#0D234A", auburn = "#E96A2C")
)

theme_cr <- function(base_size = 12, title_hjust = 0.5) {
  theme_classic(base_size = base_size) +
    theme(
      text            = element_text(face = "bold"),
      axis.title      = element_text(face = "bold", size = base_size),
      axis.text       = element_text(face = "bold", size = base_size),
      strip.text      = element_text(face = "bold", size = base_size),
      legend.position = "bottom",
      legend.title    = element_text(face = "bold", size = base_size),
      legend.text     = element_text(size = base_size),
      panel.spacing   = unit(1.5, "lines"),
      panel.border    = element_blank(),
      plot.title      = element_text(face = "bold", size = base_size + 1, hjust = title_hjust)
    )
}

# =============================================================================
# Publication layer (print-size figures, Fig 6 conventions)
# =============================================================================
# Figures are built at the size they are printed (full page = 7 in / 178 mm),
# so every size here is the printed size:
#   7 pt axis text and axis titles   6 pt labels (genes, terms, counts)
#   9 pt panel titles                11 pt panel letters
#   6.5 pt grey panel subtitles      0.25 mm axis lines and ticks
# Axis tick labels are plain (not bold); facet labels are bold text with no
# box behind them.
#
# Panel titles live in a "title strip" above each panel: the letter, then the
# title with a grey subtitle underneath. Title and subtitle start at the left
# edge of the panel's data area (where the axis line is), and the letter sits
# title_indent to the left of that, its cap top level with the title's.
#
#   p <- ggplot(...) + theme_fig()
#   pa <- fig_with_title(p, "A", "Title", "Subtitle", width_in = 3, height_in = 2.5)
#   fig_save(plot_grid(pa, pb), "07_figures/fig_xx/b_figures/fig_xx", 7, 2.5)
#
# For panels that share rows in one patchwork (e.g. Fig 6), use
# fig_panel_lefts_in() + fig_title_strip() on the assembled patchwork.

FIG_PUB <- list(
  width        = 7.0,    # in  -- full-page width (178 mm)
  base_size    = 7,      # pt  -- axis text, axis titles, legend titles
  small_size   = 6,      # pt  -- labels: genes, terms, counts, legend text
  sub_size     = 6.5,    # pt  -- panel subtitles
  title_size   = 9,      # pt  -- panel titles
  tag_size     = 11,     # pt  -- panel letters
  line         = 0.25,   # mm  -- axis lines, ticks, reference lines
  title_indent = 14,     # pt  -- gap from the letter to the title
  strip_h      = 0.42,   # in  -- title strip: title + 1-line subtitle
  strip_h2     = 0.52,   # in  -- title strip: title + 2-line subtitle
  cap_ratio    = 0.72,   # cap height / font size, used to align letter and title tops
  # --- journal rules (author guidelines) ---
  # captions go in the manuscript, not the image: subtitles are not drawn and
  # are written to <stem>_legend_notes.txt by fig_save() to draft the legend from
  show_subtitles = FALSE,
  letter_case    = "upper",          # panels labelled a-f
  max_panels     = 6,
  width_mm       = c(80, 180),       # single column to full page
  max_mb         = 10,
  dpi            = 600               # line art and graphs
)
# without subtitles the title strip only needs room for the title line
if (!FIG_PUB$show_subtitles) FIG_PUB$strip_h <- FIG_PUB$strip_h2 <- 0.24
.fig_notes <- new.env()
.fig_notes$items <- character(0)

# geom_text()/annotate() sizes are in mm: fig_pt(6) gives 6 pt text
# Palette switch for the green / blue / red family: col_pick("red", "dark")
# returns colors$red_vivid_dark when vivid = TRUE, else colors$red_dark.
# shade: "" (base), "dark" or "light".
col_pick <- function(hue, shade = "", vivid = TRUE) {
  key <- paste0(hue, if (vivid) "_vivid" else "", if (nzchar(shade)) paste0("_", shade) else "")
  if (is.null(colors[[key]])) stop("No colour '", key, "' in colors (00_theme.R)")
  colors[[key]]
}

fig_pt <- function(pt) pt / ggplot2::.pt

theme_fig <- function(base_size = FIG_PUB$base_size) {
  theme_cr(base_size = base_size, title_hjust = 0) +
    theme(
      axis.text         = element_text(colour = "black", size = base_size, face = "plain"),
      axis.title        = element_text(size = base_size, face = "bold"),
      axis.line         = element_line(linewidth = FIG_PUB$line),
      axis.ticks        = element_line(linewidth = FIG_PUB$line),
      axis.ticks.length = unit(2, "pt"),
      strip.background  = element_blank(),
      strip.text        = element_text(size = base_size, face = "bold", margin = margin(2, 2, 2, 2)),
      legend.title      = element_text(size = base_size, face = "bold"),
      legend.text       = element_text(size = FIG_PUB$small_size, face = "plain"),
      legend.key.size   = unit(8, "pt"),
      legend.margin     = margin(0, 0, 0, 0),
      panel.spacing     = unit(5, "pt"),
      plot.title        = element_text(size = base_size + 1, face = "bold", hjust = 0,
                                       margin = margin(b = 2)),
      plot.subtitle     = element_text(size = FIG_PUB$sub_size, face = "plain",
                                       colour = colors$gray_dark, hjust = 0),
      plot.margin       = margin(2, 4, 2, 2)
    )
}

# Measuring needs a graphics device; cairo handles Unicode (\u03a0, \u0394, ...)
.fig_with_device <- function(expr) {
  grDevices::cairo_pdf(tempfile(fileext = ".pdf"))
  on.exit(grDevices::dev.off())
  force(expr)
}
.fig_grob <- function(p) {
  if (inherits(p, "patchwork")) patchwork::patchworkGrob(p) else ggplot2::ggplotGrob(p)
}
.fig_panel_cols <- function(g) {
  sort(unique(g$layout$l[grepl("^panel", g$layout$name) & g$layout$name != "panel-area"]))
}

# Inches from the plot's left edge to its first (leftmost) data panel:
# plot margin + y-axis title + y-axis labels + ticks. ggplot or patchwork.
fig_panel_left_in <- function(p) {
  .fig_with_device({
    g <- .fig_grob(p)
    l <- .fig_panel_cols(g)[1]
    sum(grid::convertWidth(g$widths[seq_len(l - 1)], "in", valueOnly = TRUE))
  })
}

# Left edge of every plot's data area in a one-row patchwork (inches from
# the figure's left edge), given the width it is drawn at. Patchwork sizes
# the DATA areas by `widths` and adds each plot's own axis space, so the
# columns are not simply the widths passed to plot_layout().
fig_panel_lefts_in <- function(body, total_width) {
  .fig_with_device({
    g <- patchwork::patchworkGrob(body)
    w <- g$widths
    is_null <- vapply(seq_along(w), function(i) grid::unitType(w[i]) == "null", logical(1))
    w_in <- numeric(length(w))
    w_in[!is_null] <- grid::convertWidth(w[!is_null], "in", valueOnly = TRUE)
    w_in[is_null]  <- as.numeric(w[is_null]) / sum(as.numeric(w[is_null])) *
      (total_width - sum(w_in[!is_null]))
    vapply(.fig_panel_cols(g), function(l) sum(w_in[seq_len(l - 1)]), numeric(1))
  })
}

# Title strip for one or more panels drawn across width_in. lefts_in = where
# each title starts (inches from the strip's left edge); letters may be NA
# (no letter); subtitles may contain "\n" (use height_in = FIG_PUB$strip_h2).
fig_title_strip <- function(lefts_in, letters, titles, subtitles = NULL, width_in,
                            height_in = FIG_PUB$strip_h) {
  n <- length(titles)
  letters   <- rep_len(letters, n)
  if (identical(FIG_PUB$letter_case, "lower")) letters <- tolower(letters)
  subtitles <- if (is.null(subtitles)) rep(NA_character_, n) else rep_len(subtitles, n)
  if (!FIG_PUB$show_subtitles) {
    keep <- !is.na(subtitles)
    if (any(keep))
      .fig_notes$items <- c(.fig_notes$items,
        sprintf("(%s) %s: %s", ifelse(is.na(letters[keep]), "-", letters[keep]),
                titles[keep], gsub("\n", " ", subtitles[keep])))
    subtitles <- rep(NA_character_, n)
  }
  pt_x <- function(pt) (pt / 72) / width_in
  pt_y <- function(pt) (pt / 72) / height_in
  # placed on baselines (vjust = 0), so letter and title cap tops line up
  # whatever the font's ascent metrics
  base_title  <- 1 - pt_y(3 + FIG_PUB$cap_ratio * FIG_PUB$title_size)
  base_letter <- 1 - pt_y(3 + FIG_PUB$cap_ratio * FIG_PUB$tag_size)
  base_sub    <- base_title - pt_y(FIG_PUB$base_size * 1.5)
  p <- cowplot::ggdraw()
  for (i in seq_len(n)) {
    x <- lefts_in[i] / width_in
    if (!is.na(letters[i]))
      p <- p + cowplot::draw_label(letters[i], x = max(x - pt_x(FIG_PUB$title_indent), pt_x(0.5)),
                                   y = base_letter, hjust = 0, vjust = 0,
                                   size = FIG_PUB$tag_size, fontface = "bold")
    p <- p + cowplot::draw_label(titles[i], x = x, y = base_title, hjust = 0, vjust = 0,
                                 size = FIG_PUB$title_size, fontface = "bold")
    if (!is.na(subtitles[i]))
      p <- p + cowplot::draw_label(subtitles[i], x = x, y = base_sub, hjust = 0, vjust = 1,
                                   size = FIG_PUB$sub_size, colour = colors$gray_dark,
                                   lineheight = 0.95)
  }
  p
}

# One panel with its title strip on top, as a cowplot object sized
# width_in x height_in (height includes the strip). The title starts at the
# panel's data-area edge unless left_in is given; letters are never pushed
# past the panel's own left edge.
fig_with_title <- function(p, letter, title, subtitle = NULL, width_in, height_in,
                           strip_h = FIG_PUB$strip_h, left_in = NULL) {
  if (is.null(left_in)) left_in <- fig_panel_left_in(p)
  left_in <- max(left_in, (FIG_PUB$title_indent + 1) / 72)
  strip <- fig_title_strip(left_in, letter, title, subtitle, width_in = width_in, height_in = strip_h)
  cowplot::plot_grid(strip, p, ncol = 1, rel_heights = c(strip_h, height_in - strip_h))
}

# Save a figure as a cairo PDF (embedded fonts, Unicode-safe) and a 600 dpi PNG
# and checks the journal rules (width, file size). Subtitles collected since
# the last save go to <stem>_legend_notes.txt (text for the legend), then reset.
# Set check = FALSE for working files (single panels) that are not submitted:
# no checks and no notes file for those.
fig_save <- function(plot, stem, width_in, height_in, dpi = FIG_PUB$dpi, check = TRUE) {
  dir.create(dirname(stem), recursive = TRUE, showWarnings = FALSE)
  ggsave(paste0(stem, ".pdf"), plot, width = width_in, height = height_in,
         units = "in", device = cairo_pdf)
  ggsave(paste0(stem, ".png"), plot, width = width_in, height = height_in,
         units = "in", dpi = dpi, bg = "white")
  if (length(.fig_notes$items)) {
    if (check) writeLines(c(sprintf("Legend notes for %s (panel subtitles, not drawn in the figure)",
                         basename(stem)), "", unique(.fig_notes$items)),
               paste0(stem, "_legend_notes.txt"))
    .fig_notes$items <- character(0)
  }
  if (check) fig_check(stem, width_in, height_in)
  invisible(stem)
}

# Journal checks on a saved figure: width 80-180 mm, each file < 10 MB
fig_check <- function(stem, width_in, height_in) {
  w_mm <- width_in * 25.4
  mb <- file.size(paste0(stem, c(".pdf", ".png"))) / 1024^2
  ok_w <- w_mm >= FIG_PUB$width_mm[1] - 0.5 && w_mm <= FIG_PUB$width_mm[2] + 0.5
  msg <- sprintf("%s: %.0f x %.0f mm, PDF %.2f MB, PNG %.2f MB (%d dpi)", basename(stem),
                 w_mm, height_in * 25.4, mb[1], mb[2], FIG_PUB$dpi)
  if (!ok_w) warning(msg, " -- width outside ", FIG_PUB$width_mm[1], "-", FIG_PUB$width_mm[2], " mm", call. = FALSE)
  if (any(mb >= FIG_PUB$max_mb)) warning(msg, " -- file over ", FIG_PUB$max_mb, " MB", call. = FALSE)
  if (ok_w && all(mb < FIG_PUB$max_mb)) message(msg, " -- OK")
  invisible(ok_w && all(mb < FIG_PUB$max_mb))
}

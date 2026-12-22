# =============================================================================
# build_supplemental_pdf.R
# Combine every supplemental figure into one PDF, with a table of contents:
#   08_supplements/Supplemental_Figures_CRC_Proteomics.pdf   (contents + figures)
#   08_supplements/Supplemental_Figures_Contents.pdf         (contents only)
#
# For each source page, a header/footer page is drawn with grid (cairo_pdf):
# "Figure Sx. Title", an optional subtitle for multi-page figures, a rule,
# and "CRC Proteomics -- Supplemental Figures | page x of N". The source page
# is then stamped onto it with qpdf::pdf_overlay_stamp(), which places it at
# native size, centered -- so the figures stay vector (no rasterizing) and
# the file stays small. Each output page is the source page plus margin
# bands; header text is scaled with page width so every page reads like a
# Letter-width page when zoomed to fit.
#
# The table of contents (Letter pages, same header/footer style) lists every
# figure with its page, each page of a multi-page figure as (A), (B), ...,
# and the lettered panels (a), (b), ... drawn inside each figure. Page
# numbers are those printed in the footer of the combined PDF (contents
# pages included).
#
# To reorder, rename, add or drop figures, or to update a figure's panel
# list after changing it, edit `figures` in Section 1 and rerun.
# =============================================================================

# --- 0: Setup ------------------------------------------------------------------
setwd(rprojroot::find_rstudio_root_file())
if (!requireNamespace("pacman", quietly = TRUE)) install.packages("pacman")
pacman::p_load(qpdf, pdftools, grid, purrr, dplyr)

config <- list(
  norm_dir = "01_normalization/b_reports",
  imp_dir  = "02_imputation/b_reports",
  supp_dir = "08_supplements",
  out_pdf  = "08_supplements/Supplemental_Figures_CRC_Proteomics.pdf",
  toc_pdf  = "08_supplements/Supplemental_Figures_Contents.pdf",
  footer   = "CRC Proteomics — Supplemental Figures",
  toc_title = "Supplemental Figures — Contents"
)

# Layout, in mm at Letter width (216 mm); scaled up on wider pages
LAYOUT <- list(
  ref_width = 215.9,
  ref_height = 279.4,  # Letter height -- contents pages
  side      = 15,    # left/right margin
  band      = 27,    # top and bottom band (equal, because the stamp is centered)
  title_pt  = 14,
  sub_pt    = 10,
  foot_pt   = 8
)

# Table of contents text (pt) and spacing
TOC <- list(
  fig_pt    = 10,    # "Figure Sx. Title"
  page_pt   = 9,     # "(A) subtitle" -- pages of a multi-page figure
  panel_pt  = 8,     # "(a) panel; (b) panel ..."
  lead      = 1.4,   # line height / font size
  fig_gap   = 5,     # pt of space above each figure entry
  indent    = c(fig = 0, page = 6, panel = 6),   # mm from the left margin
  panel_indent_under_page = 12,                   # mm, panels listed under an (A)/(B) line
  num_w     = 10     # mm reserved at the right for page numbers
)

# --- 1: Figure list ------------------------------------------------------------
# One entry per supplemental figure, in order. `pages` is a tibble of
# source file, page number (1-based), subtitle (NA = none) and the panel
# titles drawn on that page (lettered a, b, c ... in order; NULL = no
# lettered panels).
#   panels = character vector  -> the same panels on every page of the figure
#   panels = list of vectors   -> one vector per page (NULL for a page without)
fig <- function(title, file, page = 1L, subtitle = NA_character_, panels = NULL) {
  pages <- tibble(file = file, page = as.integer(page), subtitle = subtitle)
  pl <- if (is.list(panels)) panels else rep(list(panels), nrow(pages))
  stopifnot(length(pl) == nrow(pages))
  pages$panels <- pl
  list(title = title, pages = pages)
}
p_norm <- function(t) file.path(config$norm_dir, t)
p_imp  <- function(t) file.path(config$imp_dir,  t)
p_supp <- function(t) file.path(config$supp_dir, t)

PANELS <- list(
  phenotype   = c("Body composition", "Strength", "Physical function"),
  sensitivity = c("DAPs per contrast", "Effect-size concordance",
                  "Agreement of DAP calls", "Where the covariate acts"),
  variability = c("Protein CV", "Mean–variance", "Missing values",
                  "Sample intensity distributions", "Sample–sample correlation",
                  "Proteins quantified", "Sample agreement"),
  wgcna       = c("Scale-free topology", "Mean connectivity", "Protein clustering and modules",
                  "Module preservation", "Preservation median rank")
)

figures <- list(
  fig("Normalization Summary — Skeletal Muscle",
      p_norm("muscle/01_normalization_summary_muscle.pdf"), 1:2,
      c("Filtering, missingness and PCA before vs after normalization",
        "Outlier diagnostics")),
  fig("Normalization Summary — Plasma",
      p_norm("plasma/01_normalization_summary_plasma.pdf"), 1:2,
      c("Filtering, missingness and PCA before vs after normalization",
        "Outlier diagnostics")),
  fig("Blood Contamination Report — Skeletal Muscle",
      p_norm("muscle/03_contamination_report_muscle.pdf"), 1:4,
      c("Blood vs muscle marker share of total intensity",
        "Blood content vs PC1",
        "Protein association with blood content",
        "Contaminant classification by type")),
  fig("Imputation QC Summary — Skeletal Muscle",
      p_imp("muscle/01_imputation_summary_muscle.pdf"), 1:3,
      c("Missingness overview", "Observed vs imputed distributions",
        "PCA before vs after imputation")),
  fig("Imputation QC Summary — Plasma",
      p_imp("plasma/01_imputation_summary_plasma.pdf"), 1:3,
      c("Missingness overview", "Observed vs imputed distributions",
        "PCA before vs after imputation")),
  fig("Participant Phenotype — Body Composition, Strength and Function",
      p_supp(c("supp_phenotype/b_figures/fig_s_phenotype_p1_pooled.pdf",
               "supp_phenotype/b_figures/fig_s_phenotype_p2_by_arm.pdf")), 1,
      c("Pooled CRE + PLA", "By supplement arm"),
      panels = PANELS$phenotype),
  fig("Supplement Arm Comparison (CRE vs PLA) — Muscle and Plasma",
      p_supp("supp_supp_groups/b_figures/fig_s_supp_groups.pdf"), 1:3,
      c("Overview: DAPs and p-value distributions per supplement contrast",
        "Volcano plots, every supplement contrast",
        "Training response by arm"),
      panels = list(c("DAPs per supplement contrast", "p-value distributions"),
                    NULL,   # single volcano panel -- the subtitle covers it
                    c("Training response by arm", "Strongest arm × training interactions"))),
  fig("Blood Covariate Sensitivity — Cancer-Status Contrasts, Skeletal Muscle",
      p_supp("supp_da_sensitivity/b_figures/fig_s_da_blood_sensitivity_cancer_muscle.pdf"),
      panels = PANELS$sensitivity),
  fig("Blood Covariate Sensitivity — Supplement Contrasts, Skeletal Muscle",
      p_supp("supp_da_sensitivity/b_figures/fig_s_da_blood_sensitivity_supp_muscle.pdf"),
      panels = PANELS$sensitivity),
  fig("Data Quality and Variability — Skeletal Muscle",
      p_supp("supp_variability/b_figures/fig_s_variability_muscle.pdf"),
      panels = PANELS$variability),
  fig("Data Quality and Variability — Plasma",
      p_supp("supp_variability/b_figures/fig_s_variability_plasma.pdf"),
      panels = PANELS$variability),
  fig("WGCNA Network Construction — Skeletal Muscle",
      p_supp("supp_wgcna/b_figures/fig_s_wgcna_muscle.pdf"),
      panels = PANELS$wgcna),
  fig("WGCNA Network Construction — Plasma",
      p_supp("supp_wgcna/b_figures/fig_s_wgcna_plasma.pdf"),
      panels = PANELS$wgcna)
)

# --- 2: Flatten to one row per output page --------------------------------------
page_tbl <- imap_dfr(figures, function(f, i) {
  multi <- nrow(f$pages) > 1
  f$pages %>%
    mutate(fig_no    = i,
           fig_title = f$title,
           title     = sprintf("Figure S%d. %s", i, f$title),
           page_lab  = if (multi) LETTERS[row_number()] else NA_character_,
           subtitle  = if (multi) {
             ifelse(is.na(subtitle), NA_character_, sprintf("(%s) %s", page_lab, subtitle))
           } else subtitle)
}) %>%
  mutate(fig_page_no = row_number())   # position among the figure pages (contents not counted)

missing <- setdiff(unique(page_tbl$file), page_tbl$file[file.exists(page_tbl$file)])
if (length(missing)) stop("Missing source PDFs:\n  ", paste(missing, collapse = "\n  "))

# Source page sizes (pt), needed to size each header page
page_tbl <- page_tbl %>%
  rowwise() %>%
  mutate(src_w = pdf_pagesize(file)$width[page],
         src_h = pdf_pagesize(file)$height[page]) %>%
  ungroup()

cat(sprintf("%d figures, %d figure pages\n", length(figures), nrow(page_tbl)))

# --- 3: Header/footer page --------------------------------------------------------
mm_pt <- 72 / 25.4

# Title, optional subtitle, rule and footer, in a viewport whose native units
# are points. Shared by the figure frames and the contents pages.
draw_header_footer <- function(W, H, side, k, title, subtitle, page_no, n_pages) {
  # Shrink a long title until it fits the text width
  title_pt <- LAYOUT$title_pt * k
  repeat {
    w <- convertWidth(grobWidth(textGrob(title, gp = gpar(fontsize = title_pt, fontface = "bold"))),
                      "native", valueOnly = TRUE)
    if (w <= W - 2 * side || title_pt <= 9 * k) break
    title_pt <- title_pt - 0.5 * k
  }
  y_title <- H - 13 * mm_pt * k
  grid.text(title, x = unit(side, "native"), y = unit(y_title, "native"),
            just = c(0, 0), gp = gpar(fontsize = title_pt, fontface = "bold"))
  y_rule <- y_title - 4 * mm_pt * k
  if (!is.na(subtitle)) {
    grid.text(subtitle, x = unit(side, "native"), y = unit(y_title - 5.5 * mm_pt * k, "native"),
              just = c(0, 0), gp = gpar(fontsize = LAYOUT$sub_pt * k, col = "grey30"))
    y_rule <- y_title - 8.5 * mm_pt * k
  }
  grid.lines(x = unit(c(side, W - side), "native"), y = unit(rep(y_rule, 2), "native"),
             gp = gpar(lwd = 0.6 * k))
  grid.text(sprintf("%s  |  page %d of %d", config$footer, page_no, n_pages),
            x = unit(W - side, "native"), y = unit(8 * mm_pt * k, "native"),
            just = c(1, 0), gp = gpar(fontsize = LAYOUT$foot_pt * k, col = "grey35"))
  invisible(y_rule)
}

# Page = source page + side margins + equal top/bottom bands. The stamp lands
# centered, so the figure sits exactly between the bands.
draw_frame <- function(out, src_w, src_h, title, subtitle, page_no, n_pages) {
  k     <- max(1, (src_w + 2 * LAYOUT$side * mm_pt) / (LAYOUT$ref_width * mm_pt))
  side  <- LAYOUT$side * mm_pt * k
  band  <- LAYOUT$band * mm_pt * k
  W <- src_w + 2 * side
  H <- src_h + 2 * band

  cairo_pdf(out, width = W / 72, height = H / 72, family = "Helvetica")
  grid.newpage()
  pushViewport(viewport(xscale = c(0, W), yscale = c(0, H)))
  draw_header_footer(W, H, side, k, title, subtitle, page_no, n_pages)
  popViewport()
  invisible(dev.off())
}

# --- 3b: Table of contents ----------------------------------------------------------
# Entries, top to bottom: one "fig" line per figure (its first page), one
# "page" line per page of a multi-page figure, and a "panels" line listing
# the lettered panels on a page. Page numbers are relative to the figure
# pages here; the contents page count is added once the layout is known.
toc_entries <- imap_dfr(figures, function(f, i) {
  pg    <- page_tbl %>% filter(fig_no == i)
  multi <- nrow(pg) > 1
  fmt_panels <- function(p) if (length(p)) paste(sprintf("(%s) %s", letters[seq_along(p)], p),
                                                 collapse = "; ") else NA_character_
  rows <- list(tibble(fig_no = i, type = "fig", text = sprintf("Figure S%d. %s", i, f$title),
                      fig_page = pg$fig_page_no[1]))
  for (j in seq_len(nrow(pg))) {
    if (multi)
      rows[[length(rows) + 1]] <- tibble(fig_no = i, type = "page", text = pg$subtitle[j],
                                         fig_page = pg$fig_page_no[j])
    pn <- fmt_panels(pg$panels[[j]])
    if (!is.na(pn))
      rows[[length(rows) + 1]] <- tibble(fig_no = i, type = if (multi) "panels_sub" else "panels",
                                         text = pn, fig_page = NA_integer_)
  }
  bind_rows(rows)
})

toc_style <- function(type) switch(type,
  fig        = list(pt = TOC$fig_pt,   face = "bold",  col = "black",  ind = TOC$indent[["fig"]]),
  page       = list(pt = TOC$page_pt,  face = "plain", col = "black",  ind = TOC$indent[["page"]]),
  panels     = list(pt = TOC$panel_pt, face = "plain", col = "grey35", ind = TOC$indent[["panel"]]),
  panels_sub = list(pt = TOC$panel_pt, face = "plain", col = "grey35", ind = TOC$panel_indent_under_page))

# Lay out the contents on Letter pages: wrap each entry to the text width
# (page numbers get their own column on the right), then paginate, keeping
# each figure's block on one page when it fits.
layout_toc <- function(entries) {
  W <- LAYOUT$ref_width * mm_pt; H <- LAYOUT$ref_height * mm_pt
  side <- LAYOUT$side * mm_pt
  top  <- H - (13 + 4 + 6) * mm_pt           # first baseline: under the title rule
  bottom <- LAYOUT$band * mm_pt              # stay above the footer band
  # measure text on a throwaway device
  grDevices::cairo_pdf(tempfile(fileext = ".pdf"), family = "Helvetica"); on.exit(grDevices::dev.off())
  str_w <- function(s, st) convertWidth(grobWidth(textGrob(s, gp = gpar(fontsize = st$pt, fontface = st$face))),
                                        "points", valueOnly = TRUE)
  wrap_w <- function(s, st, max_w) {
    words <- strsplit(s, " ")[[1]]; lines <- character(0); cur <- ""
    for (w in words) {
      cand <- if (nzchar(cur)) paste(cur, w) else w
      if (str_w(cand, st) <= max_w || !nzchar(cur)) cur <- cand else { lines <- c(lines, cur); cur <- w }
    }
    c(lines, cur)
  }
  lines <- pmap_dfr(entries, function(fig_no, type, text, fig_page) {
    st <- toc_style(type)
    max_w <- W - 2 * side - st$ind * mm_pt - TOC$num_w * mm_pt
    wl <- wrap_w(text, st, max_w)
    tibble(fig_no = fig_no, type = type, line = wl, first = seq_along(wl) == 1,
           fig_page = ifelse(seq_along(wl) == 1, fig_page, NA_integer_),
           h = st$pt * TOC$lead + ifelse(type == "fig" & seq_along(wl) == 1, TOC$fig_gap, 0))
  })
  # paginate by figure block
  avail <- top - bottom
  lines$toc_page <- NA_integer_
  pg <- 1L; used <- 0
  for (b in unique(lines$fig_no)) {
    idx <- which(lines$fig_no == b)
    block_h <- sum(lines$h[idx])
    if (used > 0 && used + block_h > avail) { pg <- pg + 1L; used <- 0 }
    for (i in idx) {                          # a block taller than a page still breaks
      if (used > 0 && used + lines$h[i] > avail) { pg <- pg + 1L; used <- 0 }
      lines$toc_page[i] <- pg; used <- used + lines$h[i]
    }
  }
  lines
}

toc_lines <- layout_toc(toc_entries)
n_toc   <- max(toc_lines$toc_page)
n_pages <- n_toc + nrow(page_tbl)
page_tbl <- page_tbl %>% mutate(page_no = n_toc + fig_page_no)
toc_lines <- toc_lines %>% mutate(page_no = n_toc + fig_page)
cat(sprintf("Contents: %d page(s); %d pages in total\n", n_toc, n_pages))

draw_toc <- function(out, lines) {
  W <- LAYOUT$ref_width * mm_pt; H <- LAYOUT$ref_height * mm_pt
  side <- LAYOUT$side * mm_pt
  top  <- H - (13 + 4 + 6) * mm_pt
  cairo_pdf(out, width = W / 72, height = H / 72, family = "Helvetica", onefile = TRUE)
  for (p in sort(unique(lines$toc_page))) {
    grid.newpage()
    pushViewport(viewport(xscale = c(0, W), yscale = c(0, H)))
    draw_header_footer(W, H, side, 1,
                       if (p == 1) config$toc_title else paste(config$toc_title, "(continued)"),
                       NA, p, n_pages)
    y <- top
    for (i in which(lines$toc_page == p)) {
      ln <- lines[i, ]; st <- toc_style(ln$type)
      y  <- y - (ln$h - st$pt * TOC$lead)              # figure gap above the entry
      x0 <- side + st$ind * mm_pt
      gp <- gpar(fontsize = st$pt, fontface = st$face, col = st$col)
      grid.text(ln$line, x = unit(x0, "native"), y = unit(y, "native"), just = c(0, 0), gp = gp)
      if (!is.na(ln$page_no)) {
        # dotted leader from the end of the text to the page number
        x_end <- x0 + convertWidth(grobWidth(textGrob(ln$line, gp = gp)), "native", valueOnly = TRUE)
        num   <- as.character(ln$page_no)
        x_num <- W - side - convertWidth(grobWidth(textGrob(num, gp = gp)), "native", valueOnly = TRUE)
        if (x_num - x_end > 12)
          grid.lines(x = unit(c(x_end + 4, x_num - 4), "native"), y = unit(rep(y + 1.5, 2), "native"),
                     gp = gpar(lty = "11", lwd = 0.6, col = "grey55"))
        grid.text(num, x = unit(W - side, "native"), y = unit(y, "native"), just = c(1, 0), gp = gp)
      }
      y <- y - st$pt * TOC$lead
    }
    popViewport()
  }
  invisible(dev.off())
}

# --- 4: Build each page and combine -----------------------------------------------
tmp <- file.path(tempdir(), "supp_build")
unlink(tmp, recursive = TRUE)
dir.create(tmp)

toc_file <- file.path(tmp, "contents.pdf")
draw_toc(toc_file, toc_lines)

page_files <- pmap_chr(page_tbl, function(file, page, subtitle, title, page_no, src_w, src_h,
                                          fig_no, ...) {
  frame <- file.path(tmp, sprintf("frame_%02d.pdf", page_no))
  src1  <- file.path(tmp, sprintf("src_%02d.pdf",   page_no))
  out   <- file.path(tmp, sprintf("page_%02d.pdf",  page_no))
  draw_frame(frame, src_w, src_h, title, subtitle, page_no, n_pages)
  pdf_subset(file, pages = page, output = src1)
  pdf_overlay_stamp(frame, stamp = src1, output = out)
  cat(sprintf("p%2d  S%-2d  %s [p%d]\n", page_no, fig_no, file, page))
  out
})

invisible(pdf_combine(c(toc_file, page_files), output = file.path(tmp, "combined.pdf")))
invisible(pdf_compress(file.path(tmp, "combined.pdf"), output = config$out_pdf))
# standalone contents: same pages as the front of the combined PDF (page
# numbers refer to the combined PDF)
invisible(pdf_compress(toc_file, output = config$toc_pdf))
unlink(tmp, recursive = TRUE)

cat(sprintf("\nWrote %s (%d pages, %.1f MB)\n",
            config$out_pdf, pdf_length(config$out_pdf), file.size(config$out_pdf) / 1e6))
cat(sprintf("Wrote %s (%d page(s))\n", config$toc_pdf, pdf_length(config$toc_pdf)))

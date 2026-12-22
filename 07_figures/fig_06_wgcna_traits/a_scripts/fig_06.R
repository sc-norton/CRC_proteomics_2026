# =============================================================================
# fig_06.R
# Figure 6 -- WGCNA module eigengene-trait correlations
# (group contrasts are in Figure 5, panel B)
#
#   (left)  Module annotation: colour bar + module name + its top GO:BP term
#   heatmap Module-trait correlations, four trait families:
#             delta (post - pre) ME vs delta trait   -- CRC
#             baseline (CRC_T1) ME vs pre_ trait      -- CRC
#             baseline ME vs trait                    -- CTL
#             baseline (CRC_T1) ME vs cancer history  -- CRC (Spearman)
#
# One row per module (largest first). Built at PRINTED size (7 in / 178 mm
# wide); every size below is the size that appears in the journal.
#
# Input : 05_wgcna/c_data/<tissue>/report_data_<tissue>.rds
# Output: 07_figures/fig_06_wgcna_traits/b_figures/fig_06_wgcna_traits_<tissue>.pdf/.png
#         07_figures/fig_06_wgcna_traits/b_figures/fig_06_delta_scatter_<tissue>.pdf/.png
#           (supplementary: delta ME vs delta trait scatter for every heatmap delta cell)
#         07_figures/fig_06_wgcna_traits/c_data/fig_06_wgcna_traits_<tissue>_data.xlsx
#
# Trait correlations follow fig_05_wgcna_trait_heatmap.R (same trait set,
# same per-family subsets, per-trait n for the p-value, BH FDR within each
# family), recomputed here from the blood-adjusted network's eigengenes.
# =============================================================================

setwd(rprojroot::find_rstudio_root_file())
if (!requireNamespace("pacman", quietly = TRUE)) install.packages("pacman")
pacman::p_load(dplyr, tidyr, tibble, stringr, purrr, ggplot2, patchwork, cowplot, ggh4x, writexl)

source("07_figures/a_scripts/00_theme.R")   # colors, theme_cr()
source("07_figures/fig_05_wgcna/a_scripts/fig_05_term_labels.R")   # GO_TERM_SHORT, go_display_label()

# --- 0: Configuration ----------------------------------------------------------
config <- list(
  tissue   = "muscle",
  fig_dir  = "07_figures/fig_06_wgcna_traits/b_figures",
  data_dir = "07_figures/fig_06_wgcna_traits/c_data",

  # trait base names: pre_<name> / post_<name> for CRC, <name> or pre_<name> for CTL
  trait_cols  = c("fat_pct", "ALM_index", "BMI",
                  "leg_ext_lbs", "chest_press_lbs", "grip_lbs"),
  cancer_cols = c("stage", "yrs_since_dx", "yrs_since_chemo"),
  ctl_group   = "CTL_T1",
  pre_group   = "CRC_T1",
  post_group  = "CRC_T2",
  fdr_method  = "BH"
)
config$wgcna_bundle <- file.path("05_wgcna/c_data", config$tissue,
                                 paste0("report_data_", config$tissue, ".rds"))
dir.create(config$fig_dir,  recursive = TRUE, showWarnings = FALSE)
dir.create(config$data_dir, recursive = TRUE, showWarnings = FALSE)

TRAIT_LABELS <- c(
  fat_pct = "BFP", ALM_index = "ALMI", BMI = "BMI", 
  leg_ext_lbs = "LE", chest_press_lbs = "CP", 
  grip_lbs = "GS",
  stage = "Stage", yrs_since_dx = "Yrs since Dx",
  yrs_since_chemo = "Yrs since Tx"
)

FAMILIES <- c(delta    = "\u0394 post \u2212 pre\n(CRC)",
              base_crc = "Baseline\n(CRC)",
              base_ctl = "Baseline\n(CTL)",
              cancer   = "Cancer history\n(CRC)")

FIG6B <- list(
  width       = 7.0,     # in
  strip_h     = 0.40,    # in -- panel title strip
  row_h       = 0.33,    # in -- heatmap row height (fits name + 2-line GO term)
  label_w     = NA,      # in -- module annotation column (bar + labels); NA = fit to the widest label
  cell_B      = 0.22,    # in -- heatmap cell width (relative; the heatmap fills the width)
  bar_w       = 0.10,    # in -- module colour bar
  family_gap  = 4,       # pt -- space between trait families
  base_size   = 7,       # pt
  small_size  = 6,       # pt
  cell_size   = 5,       # pt -- r values inside cells
  bold_r      = 0.4,     # r values with |r| above this (as displayed, 2 dp) are printed in bold
  title_size  = 9,       # pt
  tag_size    = 11,      # pt
  title_indent = 14,     # pt
  term_wrap   = 26,      # characters per line for the GO term under each module name
  bottom_in   = 1.25     # in -- strips + x labels + legend around the heatmap rows
)

PANEL_TITLES_F6B <- list(
  B = c("Module\u2013trait correlations",
        "Pearson r (Spearman for cancer history); solid outline FDR < 0.05 within family, dashed outline p < 0.05; bold |r| > 0.4")
)

# r as a cell label: 2 decimals with leading zero ("0.44", "-0.67"), no "-0.00"
fmt_r <- function(r) sprintf("%.2f", round(r, 2) + 0)   # + 0 turns -0 into 0

# --- 1: Data prep ----------------------------------------------------------------
rd <- readRDS(config$wgcna_bundle)
subject_col <- rd$config$subject_col
group_col   <- rd$config$group_col

module_order <- rd$module_membership %>%
  filter(module != "grey") %>% count(module) %>% arrange(desc(n)) %>% pull(module)

# Module annotation: top GO:BP term (lowest FDR) from the WGCNA ORA
capitalise_first <- function(x) sub("^(.)", "\\U\\1", x, perl = TRUE)
wrap_term <- function(x, width, max_lines = 2) {
  lines <- strwrap(x, width = width)
  if (length(lines) > max_lines) {
    lines <- lines[seq_len(max_lines)]
    lines[max_lines] <- paste0(substr(lines[max_lines], 1, width - 3), "...")
  }
  paste(lines, collapse = "\n")
}
module_annot <- rd$ora_table %>%
  filter(module %in% module_order) %>%
  group_by(module) %>% slice_min(p.adjust, n = 1, with_ties = FALSE) %>% ungroup() %>%
  transmute(module, top_term = capitalise_first(Description), top_term_fdr = p.adjust, top_term_id = ID,
            top_term_short = go_display_label(ID, Description)) %>%
  right_join(tibble(module = module_order), by = "module") %>%
  left_join(count(rd$module_membership, module, name = "n_proteins"), by = "module") %>%
  mutate(term_label = map_chr(coalesce(top_term_short, "No GO:BP term"), wrap_term, width = FIG6B$term_wrap),
         term_label = if_else(!is.na(top_term_fdr) & top_term_fdr >= 0.05, "No GO:BP term (FDR < 0.05)", term_label),
         module     = factor(module, levels = rev(module_order)))

# B: module-trait correlations
me_wide <- function(group) {
  rd$me_long %>%
    filter(.data[[group_col]] == group, module %in% module_order) %>%
    distinct(subject = .data[[subject_col]], module, eigengene) %>%
    pivot_wider(names_from = module, values_from = eigengene)
}
meta_subject <- rd$me_long %>% distinct(subject = .data[[subject_col]], .keep_all = TRUE)

# r, Student p with per-trait n (as WGCNA::corPvalueStudent), long format
correlate <- function(me, traits, family, method = "pearson") {
  dat <- inner_join(me, traits, by = "subject")
  tr  <- setdiff(names(traits), "subject")
  expand_grid(module = module_order, trait = tr) %>%
    mutate(r = map2_dbl(module, trait, ~ suppressWarnings(
                 cor(dat[[.x]], dat[[.y]], use = "pairwise.complete.obs", method = method))),
           n = map2_int(module, trait, ~ sum(complete.cases(dat[[.x]], dat[[.y]]))),
           t = r * sqrt((n - 2) / (1 - r^2)),
           p = 2 * pt(abs(t), df = n - 2, lower.tail = FALSE),
           family = family, method = method) %>%
    dplyr::select(-t)
}

traits_pre  <- meta_subject %>%
  dplyr::select(subject, any_of(paste0("pre_", config$trait_cols))) %>%
  rename_with(~ sub("^pre_", "", .x), -subject)
traits_post <- meta_subject %>%
  dplyr::select(subject, any_of(paste0("post_", config$trait_cols))) %>%
  rename_with(~ sub("^post_", "", .x), -subject)
delta_traits <- intersect(names(traits_pre), names(traits_post)) %>% setdiff("subject")

me_pre  <- me_wide(config$pre_group)
me_post <- me_wide(config$post_group)
me_delta <- inner_join(me_pre, me_post, by = "subject", suffix = c("_pre", "_post"))
me_delta <- bind_cols(subject = me_delta$subject,
                      map_dfc(set_names(module_order), ~ me_delta[[paste0(.x, "_post")]] -
                                                           me_delta[[paste0(.x, "_pre")]]))
traits_delta <- traits_pre %>% dplyr::select(subject, all_of(delta_traits)) %>%
  inner_join(traits_post %>% dplyr::select(subject, all_of(delta_traits)),
             by = "subject", suffix = c("_pre", "_post"))
traits_delta <- bind_cols(subject = traits_delta$subject,
                          map_dfc(set_names(delta_traits), ~ traits_delta[[paste0(.x, "_post")]] -
                                                               traits_delta[[paste0(.x, "_pre")]]))

# CTL: unprefixed column if it has CTL data, otherwise pre_<name>
ctl_ids <- rd$me_long %>% filter(.data[[group_col]] == config$ctl_group) %>%
  pull(.data[[subject_col]]) %>% unique()
meta_ctl <- meta_subject %>% filter(subject %in% ctl_ids)
ctl_col <- map_chr(set_names(config$trait_cols), function(nm) {
  for (cand in c(nm, paste0("pre_", nm)))
    if (cand %in% names(meta_ctl) && any(!is.na(meta_ctl[[cand]]))) return(cand)
  NA_character_
}) %>% purrr::discard(is.na)   # purrr:: -- scales::discard() masks it if scales is attached
traits_ctl <- meta_ctl %>% dplyr::select(subject, all_of(unname(ctl_col))) %>%
  rename_with(~ names(ctl_col)[match(.x, ctl_col)], -subject)

traits_cancer <- meta_subject %>% filter(subject %in% me_pre$subject) %>%
  dplyr::select(subject, any_of(config$cancer_cols))

trait_cor <- bind_rows(
  correlate(me_delta, traits_delta, "delta"),
  correlate(me_pre, traits_pre, "base_crc"),
  correlate(me_wide(config$ctl_group), traits_ctl, "base_ctl"),
  correlate(me_pre, traits_cancer, "cancer", method = "spearman")
) %>%
  group_by(family) %>% mutate(fdr = p.adjust(p, method = config$fdr_method)) %>% ungroup() %>%
  mutate(trait_label  = unname(coalesce(TRAIT_LABELS[trait], trait)),
         trait_label  = if_else(family == "delta", paste0("\u0394 ", trait_label), trait_label),
         trait_key    = factor(paste(family, trait, sep = "::"),
                               levels = unique(paste(family, trait, sep = "::"))),
         family_label = factor(FAMILIES[family], levels = FAMILIES),
         module       = factor(module, levels = rev(module_order)),
         cell_label   = fmt_r(r))
trait_key_labels <- setNames(trait_cor$trait_label, as.character(trait_cor$trait_key))

message(sprintf("Trait families: %s",
                paste(sprintf("%s %d traits (n = %s)", names(FAMILIES),
                              table(factor(distinct(trait_cor, family, trait)$family, levels = names(FAMILIES))),
                              tapply(trait_cor$n, factor(trait_cor$family, levels = names(FAMILIES)),
                                     function(x) paste(range(x), collapse = "-"))),
                      collapse = "; ")))

# --- 2: Panel builders ----------------------------------------------------------
r_lim <- 1
theme_f6b <- function() {
  theme_cr(base_size = FIG6B$base_size) +
    theme(axis.text        = element_text(colour = "black", size = FIG6B$small_size, face = "plain"),
          axis.text.x      = element_text(angle = 45, hjust = 1, vjust = 1, face = "bold"),
          axis.text.y      = element_blank(),
          axis.ticks       = element_blank(),
          axis.line        = element_blank(),
          axis.title       = element_blank(),
          strip.background = element_blank(),
          strip.text       = element_text(size = FIG6B$small_size, face = "bold",
                                          margin = margin(2, 1, 2, 1)),
          strip.clip       = "off",
          panel.spacing.x  = unit(FIG6B$family_gap, "pt"),
          legend.position  = "none",
          plot.margin      = margin(2, 2, 2, 2))
}
fill_scale <- function(guide = "none")
  scale_fill_gradient2(low = colors$blue, mid = "white", high = colors$red, midpoint = 0,
                       limits = c(-r_lim, r_lim), breaks = c(-1, -0.5, 0, 0.5, 1),
                       name = "r", guide = guide)

# Outlines: solid = FDR < 0.05 (within family); dashed = nominal p < 0.05 only
heat_layers <- function(df) list(
  # no borders: cells adjacent; only the trait families are separated. Outline
  # each cell in its own fill colour so PDF viewers don't show hairline seams
  geom_tile(aes(fill = r, colour = r), linewidth = 0.1),
  geom_tile(data = dplyr::filter(df, p < 0.05, fdr >= 0.05), fill = NA, colour = "black",
            linewidth = 0.4, linetype = "22", width = 0.9, height = 0.9),
  geom_tile(data = dplyr::filter(df, fdr < 0.05), fill = NA, colour = "black",
            linewidth = 0.5, width = 0.9, height = 0.9),
  geom_text(aes(label = cell_label, fontface = ifelse(abs(round(r, 2)) > FIG6B$bold_r, "bold", "plain")),
            size = FIG6B$cell_size / .pt)
)

make_annot <- function() {
  ggplot(module_annot, aes(y = module)) +
    geom_tile(aes(x = 1, fill = as.character(module)), width = 1, colour = "white", linewidth = 0.4) +
    geom_text(aes(x = 0.3, label = as.character(module)), hjust = 1, vjust = -0.15,
              size = FIG6B$base_size / .pt, fontface = "bold") +
    geom_text(aes(x = 0.3, label = term_label), hjust = 1, vjust = 1.05,
              size = FIG6B$small_size / .pt, lineheight = 0.9, colour = colors$gray_dark) +
    scale_fill_identity() +
    scale_x_continuous(limits = c(0.3 - (FIG6B$label_w - FIG6B$bar_w) / FIG6B$bar_w, 1.5),
                       expand = c(0, 0)) +
    scale_y_discrete(expand = c(0, 0)) +
    theme_void() +
    theme(plot.margin = margin(2, 0, 2, 2))
}

make_panel_B <- function() {
  df <- trait_cor
  ggplot(df, aes(x = trait_key, y = module)) +
    heat_layers(df) +
    fill_scale(guide = guide_colourbar(direction = "horizontal", title.position = "left",
                                       title.vjust = 0.8, barwidth = unit(1.3, "in"),
                                       barheight = unit(0.08, "in"))) +
    scale_colour_gradient2(low = colors$blue, mid = "white", high = colors$red, midpoint = 0,
                           limits = c(-r_lim, r_lim), guide = "none") +
    scale_x_discrete(labels = trait_key_labels, expand = c(0, 0)) +
    scale_y_discrete(expand = c(0, 0)) +
    facet_grid(. ~ family_label, scales = "free_x", space = "free_x") +
    theme_f6b() +
    theme(legend.position = "bottom", legend.justification = "center",
          legend.title = element_text(size = FIG6B$base_size, face = "bold"),
          legend.text  = element_text(size = FIG6B$small_size),
          legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(-2, 0, 0, 0))
}

# Left edge of each plot's data area (inches from the figure's left edge),
# read from the assembled patchwork
panel_lefts_in <- function(body, total_width) {
  grDevices::cairo_pdf(tempfile(fileext = ".pdf")); on.exit(grDevices::dev.off())   # cairo: Unicode-safe
  g <- patchwork::patchworkGrob(body)
  w <- g$widths
  is_null <- vapply(seq_along(w), function(i) grid::unitType(w[i]) == "null", logical(1))
  w_in <- numeric(length(w))
  w_in[!is_null] <- grid::convertWidth(w[!is_null], "in", valueOnly = TRUE)
  w_in[is_null]  <- as.numeric(w[is_null]) / sum(as.numeric(w[is_null])) * (total_width - sum(w_in[!is_null]))
  # patchwork collapses each plot's facet panels into one data column
  cols <- sort(unique(g$layout$l[grepl("^panel", g$layout$name) & g$layout$name != "panel-area"]))
  vapply(cols, function(l) sum(w_in[seq_len(l - 1)]), numeric(1))
}

# keys = names in PANEL_TITLES_F6B; letters = panel letters (NA = no letter)
title_strip_f6b <- function(lefts_in, keys, letters = rep(NA, length(keys)), width_in = FIG6B$width) {
  pt_x <- function(pt) (pt / 72) / width_in
  pt_y <- function(pt) (pt / 72) / FIG6B$strip_h
  cap <- 0.72
  base_title  <- 1 - pt_y(3 + cap * FIG6B$title_size)
  base_letter <- 1 - pt_y(3 + cap * FIG6B$tag_size)
  base_sub    <- base_title - pt_y(FIG6B$base_size * 1.5)
  p <- ggdraw()
  for (i in seq_along(keys)) {
    x <- lefts_in[i] / width_in
    if (!is.na(letters[i]))
      p <- p + draw_label(letters[i], x = max(x - pt_x(FIG6B$title_indent), pt_x(0.5)), y = base_letter,
                          hjust = 0, vjust = 0, size = FIG6B$tag_size, fontface = "bold")
    p <- p +
      draw_label(PANEL_TITLES_F6B[[keys[i]]][1], x = x, y = base_title,
                 hjust = 0, vjust = 0, size = FIG6B$title_size, fontface = "bold") +
      draw_label(PANEL_TITLES_F6B[[keys[i]]][2], x = x, y = base_sub,
                 hjust = 0, vjust = 1, size = FIG6B$base_size - 0.5, colour = colors$gray_dark,
                 lineheight = 0.95)
  }
  p
}

# --- 3: Assemble + save -----------------------------------------------------------
# Annotation column just wide enough for the widest module name / GO term line
# (measured at print size), so there is no empty margin on the left
if (is.na(FIG6B$label_w)) {
  grDevices::cairo_pdf(tempfile(fileext = ".pdf"))
  text_w <- function(x, size, face = "plain")
    max(vapply(x, function(s) grid::convertWidth(grid::grobWidth(grid::textGrob(
      s, gp = grid::gpar(fontsize = size, fontface = face))), "in", valueOnly = TRUE), numeric(1)))
  w_names <- text_w(as.character(module_annot$module), FIG6B$base_size, "bold")
  w_terms <- text_w(unlist(strsplit(module_annot$term_label, "\n")), FIG6B$small_size)
  grDevices::dev.off()
  # text ends 0.2 bar-widths left of the bar; + 2 pt plot margin + 2 pt breathing room.
  # x 1.1: PNG (ragg) and other systems can render the same text slightly wider than cairo
  FIG6B$label_w <- max(w_names, w_terms) * 1.1 + FIG6B$bar_w * 1.2 + 4 / 72
  message(sprintf("Annotation column: %.2f in", FIG6B$label_w))
}
n_rows   <- length(module_order)
n_traits <- n_distinct(trait_cor$trait_key)
n_fam    <- n_distinct(trait_cor$family)
# relative widths (inches): annotation | trait columns + family gaps
w_B  <- n_traits * FIG6B$cell_B + (FIG6B$family_gap / 72) * (n_fam - 1)
body <- make_annot() + make_panel_B() +
  plot_layout(nrow = 1, widths = grid::unit(c(FIG6B$label_w, 1), c("in", "null")))   # heatmap takes the rest

body_h <- n_rows * FIG6B$row_h + FIG6B$bottom_in + 0.2   # rows + strips/x labels/legend
fig_h  <- FIG6B$strip_h + body_h
lefts  <- panel_lefts_in(body, FIG6B$width)
strip  <- title_strip_f6b(lefts[2], "B")   # single panel: no letter
fig_06 <- plot_grid(strip, body, ncol = 1, rel_heights = c(FIG6B$strip_h, body_h))

stem <- file.path(config$fig_dir, paste0("fig_06_wgcna_traits_", config$tissue))
ggsave(paste0(stem, ".pdf"), fig_06, width = FIG6B$width, height = fig_h, units = "in", device = cairo_pdf)
ggsave(paste0(stem, ".png"), fig_06, width = FIG6B$width, height = fig_h, units = "in", dpi = 600, bg = "white")

# --- 3b: Delta scatter grid (supplementary) ------------------------------------------
# One small scatter per module x trait for the delta family of the heatmap:
# each CRC subject's (post - pre) eigengene vs (post - pre) trait, with a
# least-squares line (95% CI band) and the same r / p / FDR as the heatmap
# cell. Panel border: solid = FDR < 0.05, dashed = p < 0.05 (as in the heatmap).
SCATTER <- list(
  width      = 7.0,     # in
  panel_h    = 0.78,    # in -- per module row (panels are roughly square)
  overhead_h = 1.05,    # in -- title, trait strips, x axis title
  point_size = 0.9,
  stat_size  = 4.8,     # pt -- r / p / FDR label
  axis_size  = 5.5      # pt
)

fmt_p <- function(p) ifelse(p < 0.001, "< 0.001", paste("=", sprintf("%.3f", p)))

delta_points <- me_delta %>%
  pivot_longer(-subject, names_to = "module", values_to = "delta_me") %>%
  inner_join(pivot_longer(traits_delta, -subject, names_to = "trait", values_to = "delta_trait"),
             by = "subject", relationship = "many-to-many") %>%
  filter(!is.na(delta_me), !is.na(delta_trait))

delta_stats <- trait_cor %>% filter(family == "delta") %>%
  transmute(module = as.character(module), trait, r, p, fdr, n,
            stat_label = sprintf("r = %s\np %s\nFDR %s", fmt_r(r), fmt_p(p), fmt_p(fdr)))

trait_levels  <- delta_traits
trait_strip   <- setNames(paste0("\u0394 ", coalesce(TRAIT_LABELS[trait_levels], trait_levels)), trait_levels)
trait_strip   <- sub(" \\(", "\n(", trait_strip)          # units on a second line
as_facets <- function(df) df %>%
  mutate(module = factor(module, levels = module_order), trait = factor(trait, levels = trait_levels))
delta_points <- as_facets(delta_points)
delta_stats  <- as_facets(delta_stats)
delta_frames <- delta_stats %>% filter(p < 0.05) %>% mutate(solid = fdr < 0.05)

p_scatter <- ggplot(delta_points, aes(delta_trait, delta_me)) +
  geom_hline(yintercept = 0, linewidth = 0.2, colour = "grey80") +
  geom_vline(xintercept = 0, linewidth = 0.2, colour = "grey80") +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, colour = "black",
              fill = "grey80", linewidth = 0.4) +
  geom_point(aes(fill = module), shape = 21, size = SCATTER$point_size, stroke = 0.2, colour = "grey15") +
  geom_label(data = delta_stats, aes(x = -Inf, y = Inf, label = stat_label),
             hjust = 0, vjust = 1, size = SCATTER$stat_size / .pt, lineheight = 0.85,
             label.size = 0, label.padding = unit(1, "pt"), fill = alpha("white", 0.7),
             inherit.aes = FALSE) +
  geom_rect(data = delta_frames, aes(linetype = solid), xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf,
            fill = NA, colour = "black", linewidth = 0.45, inherit.aes = FALSE) +
  scale_linetype_manual(values = c(`TRUE` = "solid", `FALSE` = "22"), guide = "none") +
  scale_fill_manual(values = setNames(module_order, module_order), guide = "none") +
  scale_x_continuous(breaks = scales::breaks_pretty(3), expand = expansion(mult = 0.08)) +
  scale_y_continuous(breaks = scales::breaks_pretty(3), expand = expansion(mult = c(0.08, 0.55))) +
  ggh4x::facet_grid2(module ~ trait, scales = "free", independent = "none",
                     labeller = labeller(trait = trait_strip),
                     strip = ggh4x::strip_themed(
                       background_y = ggh4x::elem_list_rect(fill = module_order, colour = NA),
                       text_y = ggh4x::elem_list_text(colour = ifelse(
                         colSums(grDevices::col2rgb(module_order) * c(0.299, 0.587, 0.114)) / 255 < 0.5,
                         "white", "black")))) +
  labs(x = "\u0394 trait (post \u2212 pre)", y = "\u0394 eigengene (post \u2212 pre)",
       title = "\u0394 eigengene vs \u0394 trait (CRC)",
       subtitle = sprintf("One point per subject (n = %s); line = least squares \u00b1 95%% CI; solid border FDR < 0.05, dashed p < 0.05",
                          paste(unique(range(delta_stats$n)), collapse = "\u2013"))) +
  theme_cr(base_size = FIG6B$base_size) +
  theme(axis.text        = element_text(size = SCATTER$axis_size, face = "plain", colour = "black"),
        axis.title       = element_text(size = FIG6B$base_size, face = "bold"),
        axis.line        = element_line(linewidth = 0.25),
        axis.ticks       = element_line(linewidth = 0.25),
        axis.ticks.length = unit(1.5, "pt"),
        panel.border     = element_rect(fill = NA, colour = "grey75", linewidth = 0.25),
        panel.spacing    = unit(3, "pt"),
        strip.background.x = element_rect(fill = "grey92", colour = NA),
        strip.text.x     = element_text(size = FIG6B$small_size, face = "bold", margin = margin(2, 1, 2, 1)),
        strip.text.y     = element_text(size = FIG6B$small_size, face = "bold", angle = -90,
                                        margin = margin(1, 2, 1, 2)),
        plot.title       = element_text(size = FIG6B$title_size, face = "bold", hjust = 0),
        plot.subtitle    = element_text(size = FIG6B$base_size - 0.5, face = "plain",
                                        colour = colors$gray_dark, hjust = 0, margin = margin(0, 0, 4, 0)),
        plot.title.position = "plot",
        plot.margin      = margin(4, 4, 4, 4))

scatter_h    <- SCATTER$overhead_h + length(module_order) * SCATTER$panel_h
stem_scatter <- file.path(config$fig_dir, paste0("fig_06_delta_scatter_", config$tissue))
ggsave(paste0(stem_scatter, ".pdf"), p_scatter, width = SCATTER$width, height = scatter_h,
       units = "in", device = cairo_pdf)
ggsave(paste0(stem_scatter, ".png"), p_scatter, width = SCATTER$width, height = scatter_h,
       units = "in", dpi = 600, bg = "white")

# --- 4: Companion workbook ----------------------------------------------------------
write_xlsx(list(
  README = tibble(Note = c(
    sprintf("Figure 6 (%s): WGCNA module eigengenes (blood-adjusted network, 05_wgcna) vs traits. Rows = modules, largest first; grey omitted.", config$tissue),
    "Module_Annotation: module size and its top GO:BP term (lowest FDR) from the WGCNA module ORA.",
    paste("Trait_Correlations: per family --",
          "delta = (CRC_T2 - CRC_T1) eigengene vs (post - pre) trait;",
          "base_crc = CRC_T1 eigengene vs pre_ trait; base_ctl = CTL eigengene vs trait (unprefixed column, else pre_);",
          "cancer = CRC_T1 eigengene vs stage / years since diagnosis / chemo (Spearman).",
          "p from Student t with the per-trait complete-case n; fdr = BH within family. Solid outline fdr < 0.05; dashed outline p < 0.05 (fdr >= 0.05); r in bold where |r| > 0.4."),
    "Delta_Scatter_Points: per-subject (post - pre) eigengene and trait values plotted in fig_06_delta_scatter (one panel per module x trait); r / p / FDR on each panel = the delta rows of Trait_Correlations.",
    paste("Generated by fig_06.R on", Sys.Date()))),
  Module_Annotation = module_annot %>%
    transmute(module = as.character(module), n_proteins, top_term_id, top_term, plot_label = top_term_short,
              top_term_fdr) %>%
    arrange(match(module, module_order)),
  Trait_Correlations = trait_cor %>%
    transmute(family, family_label = as.character(family_label), module = as.character(module),
              trait, trait_label, method, n, r, p, fdr) %>%
    arrange(match(family, names(FAMILIES)), match(module, module_order)),
  Delta_Scatter_Points = delta_points %>%
    transmute(module = as.character(module), trait = as.character(trait), subject, delta_me, delta_trait) %>%
    arrange(match(module, module_order), match(trait, trait_levels), subject)
), file.path(config$data_dir, paste0("fig_06_wgcna_traits_", config$tissue, "_data.xlsx")))

message("Done. Figure 6 written to: ", stem, ".pdf; delta scatter grid: ", stem_scatter, ".pdf")

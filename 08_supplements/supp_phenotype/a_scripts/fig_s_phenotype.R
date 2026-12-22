# =============================================================================
# fig_s_phenotype.R
# Supplementary figure -- body composition, strength and physical function,
# PRE vs POST resistance training in CRC survivors (one two-page PDF)
#
#   Page 1  Pooled (CRE + PLA): PRE and POST means, Time p-value
#   Page 2  By supplement arm (CRE vs PLA): PRE and POST means per arm,
#           Group, Time and Group x Time p-values
#
# Each page:  A Body composition (7 outcomes)  B Strength (3)  C Physical function (1)
# Each panel: bars = model-estimated means +/- 95% CI; points/lines = individual
#             participants (all available observations).
#
# Model (as in fig_01_pheno.R): value ~ group * time + (1 | subject), lmerTest,
# Kenward-Roger df, one model per outcome. Pooled means / Time effect are the
# equal-weight average over CRE and PLA from the same model; Group = CRE - PLA
# averaged over PRE and POST (includes any baseline difference, so it is not a
# supplement effect on its own); Group x Time =
# (CRE POST - PRE) - (PLA POST - PRE). p-values are unadjusted (pre-specified
# outcome battery); bold = p < 0.05.
#
# Cohort: CRC survivors (cancer == "SURV") in CRE or PLA, union of the muscle
# and plasma metadata files, one row per participant (muscle file first).
#
# Input : 00_input/muscle/CRm_meta.csv, 00_input/plasma/CRp_meta.csv
# Output: 07_figures/fig_s_phenotype/b_figures/fig_s_phenotype.pdf (+ PNG per page)
#         07_figures/fig_s_phenotype/c_data/fig_s_phenotype_data.xlsx
#
# Uses the shared publication layer in 00_theme.R (built at print size).
# =============================================================================

setwd(rprojroot::find_rstudio_root_file())
if (!requireNamespace("pacman", quietly = TRUE)) install.packages("pacman")
pacman::p_load(readr, dplyr, tidyr, tibble, stringr, purrr, ggplot2, patchwork, cowplot,
               lme4, lmerTest, pbkrtest, emmeans, writexl)

source("07_figures/a_scripts/00_theme.R")   # colors, theme_fig(), fig_with_title(), fig_save()

# --- 0: Configuration ----------------------------------------------------------
config <- list(
  data_files    = c(muscle = "00_input/muscle/CRm_meta.csv",
                    plasma = "00_input/plasma/CRp_meta.csv"),
  fig_dir       = "08_supplements/supp_phenotype/b_figures",
  data_dir      = "08_supplements/supp_phenotype/c_data",
  subject_col   = "pid",
  group_col     = "supp",
  cancer_col    = "cancer",
  cancer_filter = "SURV"
)
dir.create(config$fig_dir,  recursive = TRUE, showWarnings = FALSE)
dir.create(config$data_dir, recursive = TRUE, showWarnings = FALSE)

# Outcomes: column base name, panel title, y-axis unit, section
OUTCOMES <- tribble(
  ~variable,         ~title,                  ~unit,     ~section,
  "weight_kg",       "Body mass",             "kg",      "Body composition",
  "BMI",             "BMI",                   "kg/m\u00b2", "Body composition",
  "fat_kg",          "Fat mass",              "kg",      "Body composition",
  "fat_pct",         "Body fat",              "%",       "Body composition",
  "LBM_kg",          "Lean body mass",        "kg",      "Body composition",
  "ALM_kg",          "Appendicular lean mass", "kg",     "Body composition",
  "ALM_index",       "ALM index",             "kg/m\u00b2", "Body composition",
  "grip_lbs",        "Grip strength",         "lb",      "Strength",
  "chest_press_lbs", "Chest press",           "lb",      "Strength",
  "leg_ext_lbs",     "Leg extension",         "lb",      "Strength",
  "sts_max_pwr",     "Sit-to-stand power",    "W",       "Physical function"
)
# CHECK: sit-to-stand max power unit assumed to be watts

ARM_COLS  <- c(PLA = colors$blue_dark, CRE = colors$orange)   # as in fig_01_pheno
TIME_GREY <- c(PRE = "grey80", POST = "grey40")                # pooled page

PANEL <- list(w = FIG_PUB$width / 4, h = 1.75)   # in -- one outcome panel
DF_METHOD <- "kenward-roger"

# --- 1: Data prep ----------------------------------------------------------------
pre_post_cols <- as.vector(outer(c("pre_", "post_"), OUTCOMES$variable, paste0))
first_non_na  <- function(x) { x <- x[!is.na(x)]; if (length(x)) x[1] else x[NA_integer_] }

subjects <- imap_dfr(config$data_files, function(f, tis) {
  read_csv(f, show_col_types = FALSE) %>%
    dplyr::select(subject = all_of(config$subject_col), group = all_of(config$group_col),
                  cancer = all_of(config$cancer_col), all_of(pre_post_cols)) %>%
    mutate(across(c(subject, group, cancer), as.character),
           across(all_of(pre_post_cols), as.numeric), tissue = tis)
}) %>%
  group_by(subject) %>%
  summarise(across(c(group, cancer, all_of(pre_post_cols)), first_non_na), .groups = "drop") %>%
  filter(cancer == config$cancer_filter, group %in% names(ARM_COLS))

pheno_long <- subjects %>%
  pivot_longer(all_of(pre_post_cols), names_to = "col", values_to = "value") %>%
  mutate(time     = factor(ifelse(str_starts(col, "pre_"), "PRE", "POST"), levels = c("PRE", "POST")),
         variable = str_remove(col, "^pre_|^post_"),
         group    = factor(group, levels = names(ARM_COLS))) %>%
  dplyr::select(-col) %>%
  filter(!is.na(value))

message("Participants: ", paste(sprintf("%s %d", names(table(subjects$group)), table(subjects$group)),
                                collapse = ", "))

# --- 2: Models ---------------------------------------------------------------------
emmeans::emm_options(msg.interaction = FALSE)
tidy_emm <- function(e) {
  s <- as.data.frame(summary(e, infer = c(TRUE, TRUE)))
  if ("emmean" %in% names(s)) s <- dplyr::rename(s, estimate = emmean)
  s
}

fit_one <- function(v) {
  d <- filter(pheno_long, variable == v)
  m <- lmerTest::lmer(value ~ group * time + (1 | subject), data = d)
  emm_gt <- emmeans::emmeans(m, ~ group * time, lmer.df = DF_METHOD)
  emm_t  <- emmeans::emmeans(m, ~ time,         lmer.df = DF_METHOD)
  emm_g  <- emmeans::emmeans(m, ~ group,        lmer.df = DF_METHOD)
  list(
    means_arm    = tidy_emm(emm_gt) %>% mutate(variable = v),
    means_pooled = tidy_emm(emm_t)  %>% mutate(variable = v),
    change_arm   = tidy_emm(emmeans::contrast(emm_gt, "revpairwise", by = "group", adjust = "none")) %>%
                     mutate(variable = v),
    time         = tidy_emm(emmeans::contrast(emm_t, "revpairwise", adjust = "none")) %>% mutate(variable = v),
    group        = tidy_emm(emmeans::contrast(emm_g, "revpairwise", adjust = "none")) %>% mutate(variable = v),
    interaction  = tidy_emm(emmeans::contrast(emm_gt, interaction = "revpairwise", adjust = "none")) %>%
                     mutate(variable = v),
    n = d %>% group_by(group, time) %>% summarise(n = n(), .groups = "drop") %>% mutate(variable = v),
    singular = lme4::isSingular(m, tol = 1e-4)
  )
}
fits <- map(set_names(OUTCOMES$variable), fit_one)
collect <- function(what) map_dfr(fits, what)

p_tbl <- OUTCOMES %>%
  left_join(collect("group")       %>% dplyr::select(variable, group_est = estimate, group_lo = lower.CL,
                                                     group_hi = upper.CL, p_group = p.value), by = "variable") %>%
  left_join(collect("time")        %>% dplyr::select(variable, time_est = estimate, time_lo = lower.CL,
                                                     time_hi = upper.CL, p_time = p.value), by = "variable") %>%
  left_join(collect("interaction") %>% dplyr::select(variable, int_est = estimate, int_lo = lower.CL,
                                                     int_hi = upper.CL, p_int = p.value), by = "variable") %>%
  mutate(singular_fit = map_lgl(variable, ~ fits[[.x]]$singular))

# --- 3: Panel builders -------------------------------------------------------------
fmt_p <- function(p) ifelse(p < 0.001, "p < 0.001", paste("p =", sprintf("%.3f", p)))

# p-value lines drawn top-left; bold when p < 0.05
p_label_layers <- function(lines, ps) {
  map2(seq_along(lines), ps, function(i, p) {
    annotate("text", x = -Inf, y = Inf, label = lines[i], hjust = -0.04,
             vjust = 1.3 + 1.35 * (i - 1), size = fig_pt(5.5),
             fontface = ifelse(!is.na(p) & p < 0.05, "bold", "plain"))
  })
}

y_limits <- function(v, headroom = 1.32) {
  top <- max(c(filter(pheno_long, variable == v)$value,
               fits[[v]]$means_arm$upper.CL, fits[[v]]$means_pooled$upper.CL), na.rm = TRUE)
  c(0, top * headroom)   # headroom for the p-value lines
}

theme_panel <- function() {
  theme_fig() +
    theme(axis.text.x  = element_text(lineheight = 0.9),
          axis.ticks.x = element_blank(),
          plot.title   = element_text(size = FIG_PUB$base_size, face = "bold", hjust = 0.5,
                                      margin = margin(b = 1)),
          plot.margin  = margin(2, 4, 2, 2))
}

panel_pooled <- function(v) {
  o   <- filter(OUTCOMES, variable == v)
  est <- fits[[v]]$means_pooled %>% mutate(x = as.integer(time))
  ind <- filter(pheno_long, variable == v) %>% mutate(x = as.integer(time))
  pt  <- filter(p_tbl, variable == v)
  ggplot() +
    geom_col(data = est, aes(x, estimate, fill = time), width = 0.7, colour = "black",
             linewidth = FIG_PUB$line) +
    geom_line(data = ind, aes(x, value, group = subject), colour = "grey55", linewidth = 0.25,
              alpha = 0.8) +
    geom_point(data = ind, aes(x, value), shape = 21, fill = "white", colour = "grey30",
               size = 0.8, stroke = 0.25) +
    geom_errorbar(data = est, aes(x, ymin = lower.CL, ymax = upper.CL), width = 0.18,
                  linewidth = 0.4) +
    p_label_layers(paste(fmt_p(pt$p_time)), pt$p_time) +
    scale_fill_manual(values = TIME_GREY, guide = "none") +
    scale_x_continuous(breaks = 1:2, labels = c("PRE", "POST"), expand = expansion(add = 0.5)) +
    scale_y_continuous(limits = y_limits(v, 1.2), expand = c(0, 0), breaks = scales::breaks_pretty(4)) +
    labs(title = o$title, x = NULL, y = o$unit) +
    theme_panel()
}

# x positions: PLA PRE 1, PLA POST 2, CRE PRE 3.3, CRE POST 4.3
arm_x <- function(group, time) (as.integer(group) - 1) * 2.3 + as.integer(time)

panel_arm <- function(v) {
  o   <- filter(OUTCOMES, variable == v)
  est <- fits[[v]]$means_arm %>% mutate(x = arm_x(group, time), fill = paste(group, time))
  ind <- filter(pheno_long, variable == v) %>% mutate(x = arm_x(group, time))
  pt  <- filter(p_tbl, variable == v)
  fills <- c(`PLA PRE`  = scales::alpha(ARM_COLS[["PLA"]], 0.35), `PLA POST` = ARM_COLS[["PLA"]],
             `CRE PRE`  = scales::alpha(ARM_COLS[["CRE"]], 0.35), `CRE POST` = ARM_COLS[["CRE"]])
  ggplot() +
    geom_col(data = est, aes(x, estimate, fill = fill), width = 0.8, colour = "black",
             linewidth = FIG_PUB$line) +
    geom_line(data = ind, aes(x, value, group = subject), colour = "grey55", linewidth = 0.25,
              alpha = 0.8) +
    geom_point(data = ind, aes(x, value), shape = 21, fill = "white", colour = "grey30",
               size = 0.75, stroke = 0.25) +
    geom_errorbar(data = est, aes(x, ymin = lower.CL, ymax = upper.CL), width = 0.2,
                  linewidth = 0.4) +
    p_label_layers(c(paste("Group", fmt_p(pt$p_group)), paste("Time", fmt_p(pt$p_time)),
                     paste("Group \u00d7 Time", fmt_p(pt$p_int))),
                   c(pt$p_group, pt$p_time, pt$p_int)) +
    scale_fill_manual(values = fills, guide = "none") +
    scale_x_continuous(breaks = c(1, 2, 3.3, 4.3), labels = c("PRE", "POST", "PRE", "POST"),
                       expand = expansion(add = 0.55)) +
    scale_y_continuous(limits = y_limits(v, 1.45), expand = c(0, 0), breaks = scales::breaks_pretty(4)) +
    labs(title = o$title, x = NULL, y = o$unit) +
    theme_panel() +
    theme(axis.text.x = element_text(size = FIG_PUB$small_size))
}

# arm labels drawn as a second line under PRE/POST (keeps the top clear)
add_arm_labels <- function(p) {
  p + annotate("text", x = c(1.5, 3.8), y = -Inf, label = names(ARM_COLS), vjust = 3.1,
               size = fig_pt(FIG_PUB$base_size), fontface = "bold", colour = ARM_COLS) +
    coord_cartesian(clip = "off") +
    theme(plot.margin = margin(2, 4, 9, 2))
}

# --- 4: Page assembly ----------------------------------------------------------------
section_block <- function(vars, panel_fun, letter, title, subtitle, ncol = 4, width_in) {
  plots <- map(vars, panel_fun)
  n_row <- ceiling(length(plots) / ncol)
  body  <- wrap_plots(c(plots, rep(list(plot_spacer()), n_row * ncol - length(plots))),
                      ncol = ncol)
  strip_h <- if (is.null(subtitle)) 0.3 else FIG_PUB$strip_h
  h <- strip_h + n_row * PANEL$h
  list(plot = fig_with_title(body, letter, title, subtitle, width_in = width_in, height_in = h,
                             strip_h = strip_h, left_in = (FIG_PUB$title_indent + 1) / 72),
       h = h)
}

build_page <- function(panel_fun, subtitle_A, legend_grob) {
  W <- FIG_PUB$width
  vars <- split(OUTCOMES$variable, OUTCOMES$section)
  A  <- section_block(vars[["Body composition"]], panel_fun, "A", "Body composition", subtitle_A,
                      width_in = W)
  B  <- section_block(vars[["Strength"]], panel_fun, "B", "Strength", NULL, ncol = 3,
                      width_in = W * 3 / 4)
  C  <- section_block(vars[["Physical function"]], panel_fun, "C", "Physical function", NULL,
                      ncol = 1, width_in = W / 4)
  row_BC <- plot_grid(B$plot, C$plot, nrow = 1, rel_widths = c(3, 1))
  h_leg  <- 0.45
  list(plot = plot_grid(A$plot, row_BC, legend_grob, ncol = 1, rel_heights = c(A$h, B$h, h_leg)),
       h = A$h + B$h + h_leg)
}

legend_row <- function(fills, labels, note) {
  df <- tibble(k = factor(labels, levels = labels), x = 1, y = 1)
  p <- ggplot(df, aes(x, y, fill = k)) + geom_col() +
    scale_fill_manual(values = setNames(fills, labels), name = NULL) +
    guides(fill = guide_legend(nrow = if (length(labels) > 2) 2 else 1, byrow = TRUE,
                               override.aes = list(colour = "black", linewidth = 0.25))) +
    theme_fig() + theme(legend.position = "bottom",
                        legend.text = element_text(size = FIG_PUB$small_size, margin = margin(r = 8)))
  plot_grid(cowplot::get_legend(p),
            ggdraw() + draw_label(note, x = 0, hjust = 0, size = FIG_PUB$sub_size,
                                  colour = colors$gray_dark, lineheight = 0.95),
            nrow = 1, rel_widths = c(0.38, 0.62))
}

n_arm <- table(subjects$group)
sub_common <- "Bars = model-estimated mean \u00b1 95% CI; points/lines = individual participants"

page1 <- build_page(
  panel_pooled,
  sprintf("Pooled CRE + PLA (n = %d). %s", sum(n_arm), sub_common),
  legend_row(unname(TIME_GREY), c("PRE", "POST"),
             "Mixed model: value ~ group \u00d7 time + (1 | participant).\nTime = POST \u2212 PRE averaged over arms. Bold = p < 0.05."))

page2 <- build_page(
  function(v) add_arm_labels(panel_arm(v)),
  sprintf("By supplement arm (PLA n = %d, CRE n = %d). %s", n_arm[["PLA"]], n_arm[["CRE"]], sub_common),
  legend_row(c(scales::alpha(ARM_COLS[["PLA"]], 0.35), ARM_COLS[["PLA"]],
               scales::alpha(ARM_COLS[["CRE"]], 0.35), ARM_COLS[["CRE"]]),
             c("PLA PRE", "PLA POST", "CRE PRE", "CRE POST"),
             "Group = CRE \u2212 PLA averaged over PRE and POST (CRE = creatine, PLA = placebo).\nGroup \u00d7 Time = (CRE POST \u2212 PRE) \u2212 (PLA POST \u2212 PRE).\nMixed model: value ~ group \u00d7 time + (1 | participant). Bold = p < 0.05."))

# --- 5: Save -------------------------------------------------------------------------
page_h  <- max(page1$h, page2$h)
pdf_path <- file.path(config$fig_dir, "fig_s_phenotype.pdf")
grDevices::cairo_pdf(pdf_path, width = FIG_PUB$width, height = page_h, onefile = TRUE)
print(page1$plot); print(page2$plot)
grDevices::dev.off()
fig_save(page1$plot, file.path(config$fig_dir, "fig_s_phenotype_p1_pooled"), FIG_PUB$width, page_h)
fig_save(page2$plot, file.path(config$fig_dir, "fig_s_phenotype_p2_by_arm"), FIG_PUB$width, page_h)

# --- 6: Companion workbook ------------------------------------------------------------
lab <- function(df) df %>% left_join(dplyr::select(OUTCOMES, variable, title, unit, section), by = "variable") %>%
  relocate(section, title, unit, .after = variable)
write_xlsx(list(
  README = tibble(Note = c(
    sprintf("CRC survivors (cancer == '%s') in CRE or PLA; union of muscle and plasma metadata, one row per participant. PLA n = %d, CRE n = %d.",
            config$cancer_filter, n_arm[["PLA"]], n_arm[["CRE"]]),
    "Model per outcome: lmerTest::lmer(value ~ group * time + (1 | subject)), Kenward-Roger df via emmeans; all available observations.",
    "Means_by_arm / Means_pooled: estimated marginal means with 95% CI (pooled = equal-weight average of CRE and PLA).",
    "Change_by_arm: POST - PRE within each arm. Tests: Group (CRE - PLA averaged over PRE and POST; includes any baseline difference), Time (pooled POST - PRE) and Group x Time ((CRE POST - PRE) - (PLA POST - PRE)), unadjusted p.",
    "Observations: n per arm x timepoint; Data: every participant value used.",
    "CHECK: sit-to-stand power plotted with unit 'W' -- confirm.",
    paste("Generated by fig_s_phenotype.R on", Sys.Date()))),
  Tests         = p_tbl,
  Means_by_arm  = lab(collect("means_arm")) %>% mutate(across(where(is.factor), as.character)),
  Means_pooled  = lab(collect("means_pooled")) %>% mutate(across(where(is.factor), as.character)),
  Change_by_arm = lab(collect("change_arm")) %>% mutate(across(where(is.factor), as.character)),
  Observations  = lab(collect("n")) %>% mutate(across(where(is.factor), as.character)),
  Data          = pheno_long %>% mutate(across(where(is.factor), as.character)) %>% lab()
), file.path(config$data_dir, "fig_s_phenotype_data.xlsx"))

message("Done. Phenotype figure written to ", pdf_path)

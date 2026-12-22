# =============================================================================
# fig_s_da_blood_sensitivity.R
# Supplementary figures -- muscle differential abundance with vs without the
# blood_pct covariate (robustness / sensitivity analysis)
#
# Two one-page PDFs, same layout:
#   fig_s_da_blood_sensitivity_cancer_muscle.pdf  -- CRC vs CTL, CRC+RET vs CTL,
#                                                    CRC+RET vs CRC
#   fig_s_da_blood_sensitivity_supp_muscle.pdf    -- CRE vs PLA contrasts
#
#   A  DAPs per contrast in each model, at p < 0.05, Pi < 0.05 and FDR < 0.05
#   B  logFC without vs with blood_pct (every protein); colour = where the
#      protein is a Pi < 0.05 DAP; r and slope per contrast
#   C  Agreement of DAP calls between models (direction-aware): shared,
#      lost (without only), gained (with only), direction flipped
#   D  Change in t when blood_pct is added vs each protein's blood
#      association (blood_pct_r_within, from normalization): shows the
#      covariate acts mainly on blood-associated proteins
#
# Input : 03_differential_abundance/c_data/muscle/limma_results_all_muscle.xlsx    (no covariate)
#         03_differential_abundance/c_data/muscle/limma_results_all_muscle_cv.xlsx (+ blood_pct)
#         both written by 03_differential_abundance/a_scripts/muscle/01_DA_analysis_muscle_FINAL.R
# Output: 07_figures/fig_s_da_sensitivity/b_figures/*.pdf / .png
#         07_figures/fig_s_da_sensitivity/c_data/fig_s_da_blood_sensitivity_muscle_data.xlsx
#
# Uses the shared publication layer in 00_theme.R (FIG_PUB, theme_fig,
# fig_with_title, fig_save): built at print size, 7 in wide.
# =============================================================================

setwd(rprojroot::find_rstudio_root_file())
if (!requireNamespace("pacman", quietly = TRUE)) install.packages("pacman")
pacman::p_load(readxl, dplyr, tidyr, tibble, stringr, purrr, ggplot2, patchwork, cowplot, writexl)

source("07_figures/a_scripts/00_theme.R")   # colors, theme_fig(), fig_with_title(), fig_save()

# --- 0: Configuration ----------------------------------------------------------
config <- list(
  limma_without = "03_differential_abundance/c_data/muscle/limma_results_all_muscle.xlsx",
  limma_with    = "03_differential_abundance/c_data/muscle/limma_results_all_muscle_cv.xlsx",
  fig_dir       = "08_supplements/supp_da_sensitivity/b_figures",
  data_dir      = "08_supplements/supp_da_sensitivity/c_data"
)
dir.create(config$fig_dir,  recursive = TRUE, showWarnings = FALSE)
dir.create(config$data_dir, recursive = TRUE, showWarnings = FALSE)

CONTRAST_SETS <- list(
  cancer = c(Cancer   = "CRC vs CTL",
             Residual = "CRC+RET vs CTL",
             Training = "CRC+RET vs CRC"),
  supp   = c(Baseline_supp      = "CRE vs PLA (pre)",
             Post_training_supp = "CRE vs PLA (post)",
             Training_CRE       = "Training (CRE)",
             Training_PLA       = "Training (PLA)",
             Interaction_supp   = "Interaction")
)
# two-line versions for panel A's x axis
CONTRAST_WRAP <- c(
  Cancer = "CRC\nvs CTL", Residual = "CRC+RET\nvs CTL", Training = "CRC+RET\nvs CRC",
  Baseline_supp = "CRE vs\nPLA pre", Post_training_supp = "CRE vs\nPLA post",
  Training_CRE = "Training\nCRE", Training_PLA = "Training\nPLA", Interaction_supp = "Inter-\naction"
)
SET_TITLES <- c(cancer = "group contrasts", supp = "CRE vs PLA contrasts")
SET_NOTES  <- c(cancer = NA_character_,
                supp   = "CRE = creatine, PLA = placebo (CRC group). Interaction = training response CRE \u2212 PLA.")

MODELS <- c(without = "Without blood_pct", with = "With blood_pct")
MODEL_FILL <- c(`Without blood_pct` = "#BDBDBD", `With blood_pct` = "#404040")

THRESHOLDS <- c(p = "p < 0.05", pi = "\u03a0 < 0.05", fdr = "FDR < 0.05")
CALL_THRESHOLD <- "pi"   # threshold used for panel B colours

AGREE_COLS <- c(`Both models`     = colors$green,
                `Without only`    = colors$blue,
                `With only`       = colors$red,
                `Not significant` = "grey80")
OVERLAP_COLS <- c(Shared = "#404040", `Lost (without only)` = colors$blue,
                  `Gained (with only)` = colors$red, `Direction flipped` = colors$yellow)

# --- 1: Data prep ----------------------------------------------------------------
read_model <- function(path, model, sheets) {
  map_dfr(names(sheets), function(s) {
    read_excel(path, sheet = s) %>%
      transmute(contrast = s, uniprot, gene, logFC, t, P.Value, adj.P.Val, Pi.Val,
                blood_r = blood_pct_r_within) %>%
      mutate(model = model)
  })
}

# per-threshold call: "Up" / "Down" / NA
call_at <- function(df, thr) {
  sig <- switch(thr,
                p   = df$P.Value   < 0.05,
                pi  = df$Pi.Val    < 0.05,
                fdr = df$adj.P.Val < 0.05)
  ifelse(!is.na(sig) & sig, ifelse(df$logFC > 0, "Up", "Down"), NA_character_)
}

build_sensitivity_data <- function(set) {
  sheets <- CONTRAST_SETS[[set]]
  long <- bind_rows(read_model(config$limma_without, "without", sheets),
                    read_model(config$limma_with,    "with",    sheets)) %>%
    filter(!is.na(P.Value)) %>%
    mutate(contrast_label = factor(sheets[contrast], levels = sheets))
  for (thr in names(THRESHOLDS)) long[[paste0("call_", thr)]] <- call_at(long, thr)

  wide <- long %>%
    dplyr::select(contrast, contrast_label, uniprot, gene, model, logFC, t, P.Value, adj.P.Val,
                  Pi.Val, blood_r, starts_with("call_")) %>%
    pivot_wider(names_from = model, values_from = c(logFC, t, P.Value, adj.P.Val, Pi.Val, blood_r,
                                                    starts_with("call_"))) %>%
    filter(!is.na(logFC_without), !is.na(logFC_with)) %>%
    mutate(blood_r = coalesce(blood_r_with, blood_r_without),
           delta_t = t_with - t_without)

  # A: counts
  counts <- long %>%
    pivot_longer(starts_with("call_"), names_to = "threshold", values_to = "call",
                 names_prefix = "call_") %>%
    filter(!is.na(call)) %>%
    count(contrast_label, model, threshold, call, name = "n") %>%
    complete(contrast_label, model = names(MODELS), threshold = names(THRESHOLDS),
             call = c("Up", "Down"), fill = list(n = 0L)) %>%
    group_by(contrast_label, model, threshold) %>%
    summarise(n_up = sum(n[call == "Up"]), n_down = sum(n[call == "Down"]),
              n = sum(n), .groups = "drop") %>%
    mutate(model_label = factor(MODELS[model], levels = MODELS),
           threshold_label = factor(THRESHOLDS[threshold], levels = THRESHOLDS))

  # B: agreement at CALL_THRESHOLD + concordance stats
  cw <- wide[[paste0("call_", CALL_THRESHOLD, "_with")]]
  co <- wide[[paste0("call_", CALL_THRESHOLD, "_without")]]
  wide <- wide %>%
    mutate(agreement = factor(case_when(!is.na(co) & !is.na(cw) ~ "Both models",
                                        !is.na(co) ~ "Without only",
                                        !is.na(cw) ~ "With only",
                                        TRUE ~ "Not significant"), levels = names(AGREE_COLS)))
  concordance <- wide %>%
    group_by(contrast_label) %>%
    summarise(n_proteins = n(),
              r_logFC    = cor(logFC_without, logFC_with),
              slope      = unname(coef(lm(logFC_with ~ logFC_without))[2]),
              r_t        = cor(t_without, t_with),
              median_abs_delta_logFC = median(abs(logFC_with - logFC_without)),
              rho_delta_t_blood = cor(delta_t, blood_r, method = "spearman", use = "complete.obs"),
              .groups = "drop")

  # C: overlap per threshold (direction-aware)
  overlap <- map_dfr(names(THRESHOLDS), function(thr) {
    a <- wide[[paste0("call_", thr, "_without")]]; b <- wide[[paste0("call_", thr, "_with")]]
    tibble(contrast_label = wide$contrast_label, a = a, b = b) %>%
      group_by(contrast_label) %>%
      summarise(Shared                = sum(!is.na(a) & !is.na(b) & a == b),
                `Lost (without only)` = sum(!is.na(a) & is.na(b)),
                `Gained (with only)`  = sum(is.na(a) & !is.na(b)),
                `Direction flipped`   = sum(!is.na(a) & !is.na(b) & a != b),
                n_without = sum(!is.na(a)), n_with = sum(!is.na(b)), .groups = "drop") %>%
      mutate(threshold = thr,
             jaccard = ifelse(n_without + n_with - Shared > 0,
                              Shared / (n_without + n_with - Shared), NA_real_))
  }) %>%
    mutate(threshold_label = factor(THRESHOLDS[threshold], levels = THRESHOLDS))

  list(set = set, long = long, wide = wide, counts = counts, concordance = concordance,
       overlap = overlap)
}

# --- 2: Panel builders ----------------------------------------------------------
fmt2 <- function(x) sprintf("%.2f", x)

panel_counts <- function(d) {
  sheets <- CONTRAST_SETS[[d$set]]
  wrap   <- setNames(unname(CONTRAST_WRAP[names(sheets)]), unname(sheets))
  ggplot(d$counts, aes(x = contrast_label, y = n, fill = model_label)) +
    geom_col(position = position_dodge(width = 0.75), width = 0.7, colour = "black",
             linewidth = FIG_PUB$line) +
    geom_text(aes(label = n), position = position_dodge(width = 0.75), vjust = -0.4,
              size = fig_pt(FIG_PUB$small_size)) +
    scale_fill_manual(values = MODEL_FILL, name = NULL) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.15)),
                       breaks = function(l) { b <- scales::breaks_pretty(4)(l); b[b == round(b)] }) +
    scale_x_discrete(labels = wrap) +
    facet_wrap(~ threshold_label, nrow = 1, scales = "free_y") +
    labs(x = NULL, y = "DAPs (n)") +
    theme_fig() +
    theme(legend.position = "top", legend.justification = "left",
          legend.text = element_text(size = FIG_PUB$small_size, margin = margin(r = 8)),
          legend.box.margin = margin(0, 0, -4, 0),
          axis.text.x = element_text(lineheight = 0.9,
                                     size = if (length(sheets) > 3) FIG_PUB$small_size else FIG_PUB$base_size))
}

panel_scatter <- function(d) {
  lim <- max(abs(c(d$wide$logFC_without, d$wide$logFC_with)), na.rm = TRUE)
  lab <- d$concordance %>%
    mutate(label = sprintf("r = %s\nslope = %s", fmt2(r_logFC), fmt2(slope)))
  ggplot(arrange(d$wide, agreement != "Not significant"),
         aes(logFC_without, logFC_with, colour = agreement)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = FIG_PUB$line,
                colour = "grey50") +
    geom_hline(yintercept = 0, linewidth = 0.2, colour = "grey80") +
    geom_vline(xintercept = 0, linewidth = 0.2, colour = "grey80") +
    geom_point(size = 0.5, alpha = 0.8) +
    geom_text(data = lab, aes(x = -Inf, y = Inf, label = label), inherit.aes = FALSE,
              hjust = -0.08, vjust = 1.15, size = fig_pt(FIG_PUB$small_size), lineheight = 0.9) +
    scale_colour_manual(values = AGREE_COLS, drop = FALSE,
                        name = paste0(THRESHOLDS[[CALL_THRESHOLD]], " DAP in:"),
                        guide = guide_legend(override.aes = list(size = 1.8))) +
    coord_equal(xlim = c(-lim, lim), ylim = c(-lim, lim)) +
    facet_wrap(~ contrast_label, nrow = 1) +
    labs(x = expression(log[2]*FC~"without blood_pct"), y = expression(log[2]*FC~"with blood_pct")) +
    theme_fig() +
    theme(legend.position = "bottom", legend.box.margin = margin(-4, 0, 0, 0))
}

panel_overlap <- function(d) {
  df <- d$overlap %>%
    filter(threshold %in% c("p", "pi")) %>%
    pivot_longer(names(OVERLAP_COLS), names_to = "category", values_to = "n") %>%
    mutate(category = factor(category, levels = rev(names(OVERLAP_COLS))),
           contrast_label = factor(contrast_label, levels = rev(levels(contrast_label))))
  jac <- d$overlap %>% filter(threshold %in% c("p", "pi")) %>%
    mutate(total = Shared + `Lost (without only)` + `Gained (with only)` + `Direction flipped`,
           contrast_label = factor(contrast_label, levels = rev(levels(contrast_label))),
           label = ifelse(is.na(jaccard), "J = NA", paste0("J = ", fmt2(jaccard))))
  ggplot(df, aes(x = n, y = contrast_label, fill = category)) +
    geom_col(width = 0.7) +
    geom_text(data = jac, aes(x = total, y = contrast_label, label = label), inherit.aes = FALSE,
              hjust = -0.15, size = fig_pt(FIG_PUB$small_size)) +
    scale_fill_manual(values = OVERLAP_COLS, breaks = names(OVERLAP_COLS), name = NULL) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.3)), breaks = scales::breaks_pretty(3)) +
    facet_wrap(~ threshold_label, ncol = 1, scales = "free_x") +
    labs(x = "DAPs (n)", y = NULL) +
    guides(fill = guide_legend(ncol = 2)) +
    theme_fig() +
    theme(legend.position = "bottom", legend.box.margin = margin(-4, 0, 0, 0))
}

panel_blood <- function(d) {
  lab <- d$concordance %>% mutate(label = paste0("\u03c1 = ", fmt2(rho_delta_t_blood)))
  ggplot(d$wide, aes(blood_r, delta_t)) +
    geom_hline(yintercept = 0, linewidth = 0.2, colour = "grey60") +
    geom_vline(xintercept = 0, linewidth = 0.2, colour = "grey60") +
    geom_point(size = 0.35, alpha = 0.35, colour = "grey25") +
    geom_smooth(method = "loess", formula = y ~ x, se = FALSE, colour = colors$red,
                linewidth = 0.5, span = 0.75) +
    geom_text(data = lab, aes(x = -Inf, y = Inf, label = label), inherit.aes = FALSE,
              hjust = -0.1, vjust = 1.3, size = fig_pt(FIG_PUB$small_size)) +
    facet_wrap(~ contrast_label, ncol = 1, strip.position = "right") +
    scale_x_continuous(breaks = c(-0.5, 0, 0.5)) +
    labs(x = "Protein\u2013blood_pct correlation (r, within group)",
         y = expression(Delta*italic(t)~"(with \u2212 without)")) +
    theme_fig() +
    theme(strip.text.y = element_text(angle = 0, hjust = 0))
}

# --- 3: Assemble one page per contrast set ---------------------------------------
build_page <- function(d) {
  k <- length(CONTRAST_SETS[[d$set]])
  W <- FIG_PUB$width
  h_A <- 2.0; h_B <- 2.45 + 0.1 * (k <= 3); h_CD <- 0.55 + 0.62 * k + 0.9
  A <- fig_with_title(panel_counts(d), "A", "DAPs per contrast",
                      "Each model, at three significance thresholds", W, h_A)
  B <- fig_with_title(panel_scatter(d), "B", "Effect-size concordance",
                      sprintf("All %s proteins; colour = %s DAP status; dashed line = identity",
                              format(max(d$concordance$n_proteins), big.mark = ","),
                              THRESHOLDS[[CALL_THRESHOLD]]), W, h_B)
  C <- fig_with_title(panel_overlap(d), "C", "Agreement of DAP calls",
                      "Direction-aware; J = Jaccard index", W * 0.5, h_CD)
  D <- fig_with_title(panel_blood(d), "D", "Where the covariate acts",
                      "Change in t vs protein blood association", W * 0.5, h_CD)
  page <- plot_grid(A, B, plot_grid(C, D, nrow = 1), ncol = 1, rel_heights = c(h_A, h_B, h_CD))
  # figure-level note (supp set: group abbreviations)
  note <- SET_NOTES[[d$set]]
  h <- h_A + h_B + h_CD
  if (!is.na(note)) {
    page <- plot_grid(page, ggdraw() + draw_label(note, x = 0.01, hjust = 0, size = FIG_PUB$sub_size,
                                                  colour = colors$gray_dark),
                      ncol = 1, rel_heights = c(h, 0.2))
    h <- h + 0.2
  }
  list(plot = page, height = h)
}       

sens <- map(set_names(names(CONTRAST_SETS)), build_sensitivity_data)
for (set in names(sens)) {
  pg <- build_page(sens[[set]])
  fig_save(pg$plot, file.path(config$fig_dir, sprintf("fig_s_da_blood_sensitivity_%s_muscle", set)),
           FIG_PUB$width, pg$height)
}

# --- 4: Companion workbook ----------------------------------------------------------
export <- function(set, what) sens[[set]][[what]] %>%
  mutate(across(where(is.factor), as.character)) %>% mutate(contrast_set = set, .before = 1)
write_xlsx(list(
  README = tibble(Note = c(
    "Muscle limma results without (limma_results_all_muscle.xlsx) vs with blood_pct as a covariate (limma_results_all_muscle_cv.xlsx); same samples, same random-subject term.",
    "Counts: DAPs per contrast x model x threshold (p = P.Value, pi = Pi-value, fdr = BH-adjusted), split Up / Down by logFC sign.",
    "Concordance: per contrast, Pearson r and OLS slope of logFC (with ~ without), Pearson r of t, median |change in logFC|, and Spearman rho between the change in t (with - without) and each protein's blood_pct_r_within.",
    "Overlap: direction-aware agreement of DAP calls between models per threshold; Jaccard = shared / union.",
    "Proteins: every protein x contrast with both models' logFC, t, P, FDR, Pi and calls.",
    paste("Generated by fig_s_da_blood_sensitivity.R on", Sys.Date()))),
  Counts      = bind_rows(export("cancer", "counts"),      export("supp", "counts")),
  Concordance = bind_rows(export("cancer", "concordance"), export("supp", "concordance")),
  Overlap     = bind_rows(export("cancer", "overlap"),     export("supp", "overlap")),
  Proteins    = bind_rows(export("cancer", "wide"),        export("supp", "wide"))
), file.path(config$data_dir, "fig_s_da_blood_sensitivity_muscle_data.xlsx"))

message("Done. Sensitivity figures written to ", config$fig_dir)

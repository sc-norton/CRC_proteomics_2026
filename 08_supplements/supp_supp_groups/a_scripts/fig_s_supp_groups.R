# =============================================================================
# fig_s_supp_groups.R
# Supplementary figure set -- does the supplement arm matter? CRE vs PLA
# within the CRC group, muscle and plasma (one multi-page PDF)
#
#   Page 1  Overview
#     A  DAPs per supplement contrast, muscle and plasma, at p / Pi / FDR < 0.05
#     B  p-value distributions per contrast (flat = no more signal than chance)
#   Page 2  Volcano plots, every supplement contrast x tissue
#   Page 3  Training response by arm
#     A  Training logFC in CRE vs PLA, every protein (same response -> diagonal)
#     B  Proteins with the strongest arm x training interaction: training
#        logFC +/- 95% CI in each arm
#
# Contrasts (limma, CRC participants only, subject as random effect):
#   CRE vs PLA (pre)   Baseline_supp      = CRE_T1 - PLA_T1
#   CRE vs PLA (post)  Post_training_supp = CRE_T2 - PLA_T2
#   Training (CRE)     Training_CRE       = CRE_T2 - CRE_T1
#   Training (PLA)     Training_PLA       = PLA_T2 - PLA_T1
#   Interaction        Interaction_supp   = (CRE_T2 - CRE_T1) - (PLA_T2 - PLA_T1)
#
# Input : muscle -- 03_differential_abundance/c_data/muscle/limma_results_all_muscle_cv.xlsx
#                   (blood_pct-adjusted model, as in the main figures)
#         plasma -- 03_differential_abundance/c_data/plasma/limma_results_all_plasma.xlsx
#         group sizes from the normalized data in 01_normalization/c_data/
# Output: 07_figures/fig_s_supp_groups/b_figures/fig_s_supp_groups.pdf (+ one PNG per page)
#         07_figures/fig_s_supp_groups/c_data/fig_s_supp_groups_data.xlsx
#
# Uses the shared publication layer in 00_theme.R (built at print size).
# =============================================================================

setwd(rprojroot::find_rstudio_root_file())
if (!requireNamespace("pacman", quietly = TRUE)) install.packages("pacman")
pacman::p_load(readxl, dplyr, tidyr, tibble, stringr, purrr, ggplot2, ggrepel, patchwork,
               cowplot, writexl)

source("07_figures/a_scripts/00_theme.R")   # colors, theme_fig(), fig_with_title(), fig_save()

# --- 0: Configuration ----------------------------------------------------------
config <- list(
  limma = c(Muscle = "03_differential_abundance/c_data/muscle/limma_results_all_muscle_cv.xlsx",
            Plasma = "03_differential_abundance/c_data/plasma/limma_results_all_plasma.xlsx"),
  norm  = c(Muscle = "01_normalization/c_data/muscle/02_normalized_data_muscle.RDS",
            Plasma = "01_normalization/c_data/plasma/02_normalized_data_plasma.RDS"),
  fig_dir  = "08_supplements/supp_supp_groups/b_figures",
  data_dir = "08_supplements/supp_supp_groups/c_data"
)
dir.create(config$fig_dir,  recursive = TRUE, showWarnings = FALSE)
dir.create(config$data_dir, recursive = TRUE, showWarnings = FALSE)

TISSUES <- c("Muscle", "Plasma")
SUPP_CONTRASTS <- c(Baseline_supp      = "CRE vs PLA (pre)",
                    Post_training_supp = "CRE vs PLA (post)",
                    Training_CRE       = "Training (CRE)",
                    Training_PLA       = "Training (PLA)",
                    Interaction_supp   = "Interaction")
CONTRAST_WRAP <- c(Baseline_supp = "CRE vs\nPLA pre", Post_training_supp = "CRE vs\nPLA post",
                   Training_CRE = "Training\nCRE", Training_PLA = "Training\nPLA",
                   Interaction_supp = "Inter-\naction")
THRESHOLDS <- c(p = "p < 0.05", pi = "\u03a0 < 0.05", fdr = "FDR < 0.05")

PAGE <- list(width = FIG_PUB$width, height = 9.0)   # in -- every page the same size
N_LABEL  <- 3      # volcano: proteins labelled per direction
N_INTER  <- 10     # page 3B: interaction proteins shown per tissue

TISSUE_FILL <- c(Muscle = colors$pink_light, Plasma = colors$aqua_light)   # same white / grey scheme as Fig 2 alt
ARM_COLS    <- c(CRE = colors$red, PLA = colors$blue)

# --- 1: Data prep ----------------------------------------------------------------
res <- map_dfr(TISSUES, function(tis) {
  map_dfr(names(SUPP_CONTRASTS), function(s) {
    read_excel(config$limma[[tis]], sheet = s) %>%
      transmute(uniprot, gene = coalesce(gene, uniprot), logFC, CI.L, CI.R, t,
                P.Value, adj.P.Val, Pi.Val) %>%
      mutate(tissue = tis, contrast = s)
  })
}) %>%
  filter(!is.na(P.Value)) %>%
  mutate(tissue   = factor(tissue, levels = TISSUES),
         contrast_label = factor(SUPP_CONTRASTS[contrast], levels = SUPP_CONTRASTS),
         dir      = if_else(logFC > 0, "Up", "Down"),
         call_pi  = if_else(Pi.Val < 0.05, dir, "NS"))

# group sizes (samples per supplement x timepoint, per tissue)
group_n <- map_dfr(TISSUES, function(tis) {
  m <- readRDS(config$norm[[tis]])$metadata
  count(m, supp_time, name = "n") %>% mutate(tissue = tis)
}) %>% filter(supp_time != "CTL_T1")
n_note <- group_n %>%
  group_by(tissue) %>%
  summarise(txt = paste(sprintf("%s %d", sub("_T1", " pre", sub("_T2", " post", supp_time)), n),
                        collapse = ", "), .groups = "drop") %>%
  mutate(txt = paste0(tissue, ": ", txt)) %>% pull(txt) %>% paste(collapse = "; ")

counts <- map_dfr(names(THRESHOLDS), function(thr) {
  sig <- switch(thr, p = res$P.Value < 0.05, pi = res$Pi.Val < 0.05, fdr = res$adj.P.Val < 0.05)
  res %>% mutate(sig = sig) %>%
    group_by(tissue, contrast, contrast_label) %>%
    summarise(n_up = sum(sig & logFC > 0), n_down = sum(sig & logFC < 0),
              n_tested = n(), .groups = "drop") %>%
    mutate(threshold = thr)
}) %>%
  mutate(n = n_up + n_down,
         threshold_label = factor(THRESHOLDS[threshold], levels = THRESHOLDS),
         expected_p = ifelse(threshold == "p", 0.05 * n_tested, NA_real_))

# --- 2: Page builders ----------------------------------------------------------
note_strip <- function(txt, h = 0.22) {
  ggdraw() + draw_label(txt, x = 0.01, hjust = 0, size = FIG_PUB$sub_size,
                        colour = colors$gray_dark, lineheight = 0.95)
}

# Page 1 -----------------------------------------------------------------------
page1 <- function() {
  pA <- ggplot(counts, aes(x = factor(contrast, levels = names(SUPP_CONTRASTS)), y = n, fill = tissue)) +
    geom_col(position = position_dodge(width = 0.78), width = 0.72, colour = "black",
             linewidth = FIG_PUB$line) +
    geom_text(aes(label = n), position = position_dodge(width = 0.78), vjust = -0.4,
              size = fig_pt(FIG_PUB$small_size)) +
    # expected false positives at p < 0.05 if nothing differed
    geom_errorbar(data = filter(counts, threshold == "p"),
                  aes(ymin = expected_p, ymax = expected_p), position = position_dodge(width = 0.78),
                  width = 0.6, linetype = "22", linewidth = 0.35, colour = colors$red) +
    scale_fill_manual(values = TISSUE_FILL, name = NULL) +
    scale_x_discrete(labels = CONTRAST_WRAP) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.15)),
                       breaks = function(l) { b <- scales::breaks_pretty(4)(l); b[b == round(b)] }) +
    facet_wrap(~ threshold_label, nrow = 1, scales = "free_y") +
    labs(x = NULL, y = "DAPs (n)") +
    theme_fig() +
    theme(legend.position = "top", legend.justification = "left",
          legend.text = element_text(size = FIG_PUB$small_size, margin = margin(r = 8)),
          legend.box.margin = margin(0, 0, -4, 0),
          axis.text.x = element_text(size = FIG_PUB$small_size, lineheight = 0.9))

  pB <- ggplot(res, aes(P.Value)) +
    geom_histogram(aes(fill = tissue), breaks = seq(0, 1, 0.05), colour = "black",
                   linewidth = 0.15) +
    # height if p-values were uniform (no true differences)
    geom_hline(data = distinct(counts, tissue, contrast_label, n_tested),
               aes(yintercept = n_tested / 20), linetype = "22", linewidth = 0.35,
               colour = colors$red) +
    scale_fill_manual(values = TISSUE_FILL, guide = "none") +
    scale_x_continuous(breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.08)), breaks = scales::breaks_pretty(3)) +
    facet_grid(tissue ~ contrast_label, scales = "free_y") +
    labs(x = "p-value", y = "Proteins (n)") +
    theme_fig() +
    theme(strip.text.y = element_text(angle = -90))

  W <- PAGE$width
  h_A <- 2.7; h_note <- 0.4; h_B <- PAGE$height - h_A - h_note
  A <- fig_with_title(pA, "A", "DAPs per supplement contrast",
                      "Muscle (blood_pct-adjusted) and plasma; red dashes = 5% of proteins tested (chance at p < 0.05)",
                      W, h_A)
  B <- fig_with_title(pB, "B", "p-value distributions",
                      "Red dashes = expected height with no true differences (uniform p-values)", W, h_B)
  plot_grid(A, B, note_strip(paste0(
    "CRE = creatine, PLA = placebo (CRC group only). Interaction = training response CRE \u2212 PLA.\n",
    "Samples: ", n_note, ".")), ncol = 1, rel_heights = c(h_A, h_B, h_note))
}

# Page 2 -----------------------------------------------------------------------
page2 <- function() {
  lab <- res %>% filter(call_pi != "NS") %>%
    group_by(tissue, contrast_label, call_pi) %>%
    slice_min(Pi.Val, n = N_LABEL, with_ties = FALSE) %>% ungroup()
  cnt <- res %>% filter(call_pi != "NS") %>% count(tissue, contrast_label, call_pi) %>%
    mutate(x = ifelse(call_pi == "Up", Inf, -Inf), hjust = ifelse(call_pi == "Up", 1.3, -0.3),
           colour = ifelse(call_pi == "Up", colors$red, colors$blue))
  xlim <- quantile(abs(res$logFC), 0.999, na.rm = TRUE)
  p <- ggplot(res, aes(logFC, -log10(P.Value))) +
    geom_vline(xintercept = 0, linewidth = 0.25, linetype = "dashed", colour = "grey60") +
    geom_point(data = filter(res, call_pi == "NS"), colour = "grey75", size = 0.35) +
    geom_point(data = filter(res, call_pi != "NS"), aes(colour = call_pi), size = 0.6) +
    geom_text_repel(data = lab, aes(label = gene), size = fig_pt(5.5), fontface = "italic",
                    max.overlaps = Inf, box.padding = 0.2, point.padding = 0.1,
                    min.segment.length = 0.05, segment.size = 0.2, seed = 42) +
    geom_text(data = cnt, aes(x = x, y = Inf, label = n, hjust = hjust), vjust = 1.4,
              size = fig_pt(FIG_PUB$small_size), fontface = "bold", colour = cnt$colour,
              inherit.aes = FALSE) +
    scale_colour_manual(values = c(Up = colors$red, Down = colors$blue), name = "\u03a0 < 0.05") +
    scale_y_continuous(expand = expansion(mult = c(0.02, 0.15))) +
    coord_cartesian(xlim = c(-xlim, xlim)) +
    facet_grid(contrast_label ~ tissue, scales = "free_y") +
    labs(x = expression(log[2]~"fold change"), y = expression(-log[10]~italic(p))) +
    guides(colour = guide_legend(override.aes = list(size = 1.8))) +
    theme_fig() +
    theme(legend.position = "bottom", legend.box.margin = margin(-4, 0, 0, 0),
          strip.text.y = element_text(angle = -90))
  h_note <- 0.25
  plot_grid(fig_with_title(p, "A", "Volcano plots",
                           sprintf("\u03a0 < 0.05 proteins coloured (counts in the top corners); top %d per direction labelled",
                                   N_LABEL),
                           PAGE$width, PAGE$height - h_note),
            note_strip("Fold changes: CRE \u2212 PLA for the between-arm contrasts; post \u2212 pre for training; (CRE post \u2212 pre) \u2212 (PLA post \u2212 pre) for the interaction."),
            ncol = 1, rel_heights = c(PAGE$height - h_note, h_note))
}

# Page 3 -----------------------------------------------------------------------
training_wide <- res %>%
  filter(contrast %in% c("Training_CRE", "Training_PLA")) %>%
  dplyr::select(tissue, uniprot, gene, contrast, logFC, CI.L, CI.R, Pi.Val) %>%
  mutate(arm = sub("Training_", "", contrast)) %>%
  dplyr::select(-contrast) %>%
  pivot_wider(names_from = arm, values_from = c(logFC, CI.L, CI.R, Pi.Val)) %>%
  filter(!is.na(logFC_CRE), !is.na(logFC_PLA)) %>%
  mutate(sig = factor(case_when(Pi.Val_CRE < 0.05 & Pi.Val_PLA < 0.05 ~ "Both arms",
                                Pi.Val_CRE < 0.05 ~ "CRE only",
                                Pi.Val_PLA < 0.05 ~ "PLA only",
                                TRUE ~ "Neither"),
                      levels = c("Both arms", "CRE only", "PLA only", "Neither")))
training_stats <- training_wide %>% group_by(tissue) %>%
  summarise(n = n(), r = cor(logFC_CRE, logFC_PLA),
            slope = unname(coef(lm(logFC_CRE ~ logFC_PLA))[2]), .groups = "drop")

interaction_top <- res %>%
  filter(contrast == "Interaction_supp") %>%
  group_by(tissue) %>% slice_min(Pi.Val, n = N_INTER, with_ties = FALSE) %>% ungroup() %>%
  dplyr::select(tissue, uniprot, gene, int_logFC = logFC, int_P = P.Value, int_FDR = adj.P.Val,
                int_Pi = Pi.Val) %>%
  left_join(training_wide %>% dplyr::select(tissue, uniprot, starts_with("logFC_"),
                                            starts_with("CI.")),
            by = c("tissue", "uniprot"))

page3 <- function() {
  lim <- quantile(abs(c(training_wide$logFC_CRE, training_wide$logFC_PLA)), 0.999, na.rm = TRUE) * 1.05
  st <- training_stats %>% mutate(label = sprintf("r = %.2f\nslope = %.2f\nn = %s", r, slope,
                                                  format(n, big.mark = ",")))
  pA <- ggplot(arrange(training_wide, sig != "Neither"), aes(logFC_PLA, logFC_CRE, colour = sig)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = FIG_PUB$line,
                colour = "grey50") +
    geom_hline(yintercept = 0, linewidth = 0.2, colour = "grey80") +
    geom_vline(xintercept = 0, linewidth = 0.2, colour = "grey80") +
    geom_point(size = 0.6, alpha = 0.85) +
    geom_text(data = st, aes(x = -Inf, y = Inf, label = label), inherit.aes = FALSE,
              hjust = -0.08, vjust = 1.1, size = fig_pt(FIG_PUB$small_size), lineheight = 0.9) +
    scale_colour_manual(values = c(`Both arms` = colors$green, `CRE only` = ARM_COLS[["CRE"]],
                                   `PLA only` = ARM_COLS[["PLA"]], Neither = "grey80"),
                        name = "\u03a0 < 0.05 training effect in:", drop = FALSE,
                        guide = guide_legend(override.aes = list(size = 1.8))) +
    coord_equal(xlim = c(-lim, lim), ylim = c(-lim, lim)) +
    facet_wrap(~ tissue, nrow = 1) +
    labs(x = expression("Training "*log[2]*FC~"(PLA)"), y = expression("Training "*log[2]*FC~"(CRE)")) +
    theme_fig() +
    theme(legend.position = "bottom", legend.box.margin = margin(-4, 0, 0, 0),
          legend.title = element_text(margin = margin(r = 6)))

  long <- interaction_top %>%
    pivot_longer(c(logFC_CRE, logFC_PLA, CI.L_CRE, CI.L_PLA, CI.R_CRE, CI.R_PLA),
                 names_to = c(".value", "arm"), names_sep = "_") %>%
    group_by(tissue) %>%
    mutate(label = sprintf("%s (\u03a0 %s)", gene,
                           ifelse(int_Pi < 0.001, "< 0.001", paste("=", sprintf("%.3f", int_Pi)))),
           label = factor(label, levels = rev(unique(label[order(int_Pi)])))) %>%
    ungroup()
  pB_one <- function(tis) {
    d <- filter(long, tissue == tis)
    ggplot(d, aes(x = logFC, y = label, colour = arm)) +
      geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey60") +
      geom_errorbarh(aes(xmin = CI.L, xmax = CI.R), height = 0, linewidth = 0.4,
                     position = position_dodge(width = 0.55)) +
      geom_point(size = 1.3, position = position_dodge(width = 0.55)) +
      scale_colour_manual(values = ARM_COLS, name = "Training effect in:") +
      coord_cartesian(clip = "off") +
      labs(x = expression("Training "*log[2]*FC~"(95% CI)"), y = NULL, title = tis) +
      theme_fig() +
      theme(axis.text.y = element_text(face = "italic", size = FIG_PUB$small_size),
            legend.position = "bottom", legend.box.margin = margin(-4, 0, 0, 0),
            plot.title = element_text(size = FIG_PUB$base_size + 1))
  }
  pB <- pB_one("Muscle") + pB_one("Plasma") + plot_layout(guides = "collect") &
    theme(legend.position = "bottom")

  W <- PAGE$width; h_A <- 3.9; h_note <- 0.25; h_B <- PAGE$height - h_A - h_note
  A <- fig_with_title(pA, "A", "Training response by arm",
                      "Every protein; points on the dashed line respond the same in both arms", W, h_A)
  B <- fig_with_title(pB, "B", "Strongest arm \u00d7 training interactions",
                      sprintf("Top %d proteins per tissue by interaction \u03a0-value (none at FDR < 0.05)",
                              N_INTER), W, h_B)
  plot_grid(A, B, note_strip("Training log2FC = post \u2212 pre within each arm; bars = 95% CI from limma."),
            ncol = 1, rel_heights = c(h_A, h_B, h_note))
}

# --- 3: Save -----------------------------------------------------------------------
pages <- list(page1(), page2(), page3())
pdf_path <- file.path(config$fig_dir, "fig_s_supp_groups.pdf")
grDevices::cairo_pdf(pdf_path, width = PAGE$width, height = PAGE$height, onefile = TRUE)
walk(pages, print)
grDevices::dev.off()
iwalk(pages, function(p, i)
  ggsave(file.path(config$fig_dir, sprintf("fig_s_supp_groups_p%d.png", i)), p,
         width = PAGE$width, height = PAGE$height, units = "in", dpi = 600, bg = "white"))

# --- 4: Companion workbook ----------------------------------------------------------
n_fdr_int <- counts %>% filter(threshold == "fdr", contrast == "Interaction_supp")
write_xlsx(list(
  README = tibble(Note = c(
    "Supplement arms within the CRC group: CRE (creatine) vs PLA (placebo). Muscle = blood_pct-adjusted limma model (limma_results_all_muscle_cv.xlsx); plasma = limma_results_all_plasma.xlsx.",
    paste("Samples per arm x timepoint --", n_note),
    "Counts: DAPs per tissue x contrast x threshold; expected_p = 5% of proteins tested (false positives expected at p < 0.05 if nothing differed).",
    "Results: every protein x tissue x supplement contrast (logFC, 95% CI, t, P, FDR, Pi).",
    "Training_by_arm: training logFC (post - pre) in each arm side by side; Training_concordance: r and slope (CRE ~ PLA) per tissue.",
    sprintf("Interaction_top: the %d proteins per tissue with the lowest interaction Pi-value, with both arms' training logFC and CI.", N_INTER),
    paste("Generated by fig_s_supp_groups.R on", Sys.Date()))),
  Group_sizes          = group_n,
  Counts               = counts %>% mutate(across(where(is.factor), as.character)),
  Results              = res %>% mutate(across(where(is.factor), as.character)) %>%
                           dplyr::select(tissue, contrast, contrast_label, uniprot, gene, logFC, CI.L, CI.R,
                                         t, P.Value, adj.P.Val, Pi.Val),
  Training_by_arm      = training_wide %>% mutate(across(where(is.factor), as.character)),
  Training_concordance = training_stats %>% mutate(tissue = as.character(tissue)),
  Interaction_top      = interaction_top %>% mutate(tissue = as.character(tissue))
), file.path(config$data_dir, "fig_s_supp_groups_data.xlsx"))

message("Done. Figure set written to ", pdf_path)

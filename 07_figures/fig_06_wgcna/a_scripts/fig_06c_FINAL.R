# =============================================================================
# fig_06c_FINAL.R
# Figure 6c -- can WGCNA module eigengenes distinguish the groups? (ROC / AUC)
#
#   a  AUC (95% CI) of each module eigengene for three comparisons, plus a
#      combined model of all modules (cross-validated). AUC > 0.5 = eigengene
#      higher in the second group named (CRC, CRC+RET).
#        CRC vs CTL       CRC_T1 vs CTL_T1            independent groups
#        CRC+RET vs CRC   CRC_T2 vs CRC_T1            paired: subjects with both
#        CRC+RET vs CTL   CRC_T2 vs CTL_T1            independent groups
#   b  ROC curves per comparison: each module (thin, module colour) and the
#      combined model's cross-validated ROC (black). Each module's curve is
#      drawn in the direction of its difference (dashed = eigengene lower in
#      the first group named), so every curve sits above the diagonal; panel a
#      keeps the signed AUC.
#
# Per module: pROC AUC. 95% CI: DeLong (independent) or subject-level
# bootstrap of the pairs (paired). p: Wilcoxon rank-sum (independent) or
# signed-rank on the per-subject change (paired); BH FDR across modules within
# each comparison.
#
# Combined model: ridge logistic regression (glmnet, alpha = 0) on all module
# eigengenes, lambda by inner 5-fold CV (folds by subject), evaluated by
# leave-one-subject-out CV (both samples of a subject held out together).
# AUC of the out-of-fold predictions; CI by subject-level bootstrap of those
# predictions; p by permutation (labels shuffled, or flipped within subject
# for the paired comparison; whole CV repeated).
#
# CAVEATS (as 05_wgcna section 6f): small n, so CIs are wide. Per-module AUC is
# in-sample: the eigengenes were derived from these samples (unsupervised, so
# no label leakage, but not an external validation). Muscle CRC vs CTL and
# CRC+RET vs CTL are confounded with biopsy method.
#
# Input : 05_wgcna/c_data/<tissue>/report_data_<tissue>.rds
# Output: 07_figures/fig_06_wgcna/b_figures/fig_06c_wgcna_auc_<tissue>.pdf/.png (+ legend notes)
#         07_figures/fig_06_wgcna/c_data/fig_06c_auc_<tissue>.xlsx
#         07_figures/fig_06_wgcna/c_data/fig_06c_combined_cv_<tissue>.rds  (cache)
# =============================================================================

setwd(rprojroot::find_rstudio_root_file())
if (!requireNamespace("pacman", quietly = TRUE)) install.packages("pacman")
pacman::p_load(dplyr, tidyr, tibble, stringr, purrr, ggplot2, patchwork, cowplot, pROC, glmnet, writexl)

source("07_figures/a_scripts/00_theme.R")                          # colors, FIG_PUB, theme_fig(), fig_with_title(), fig_save()
source("07_figures/fig_06_wgcna/a_scripts/fig_06_term_labels.R")   # go_display_label()

# --- 0: Configuration ----------------------------------------------------------
TISSUE <- "muscle"   # "muscle" or "plasma"

config <- list(
  bundle   = file.path("05_wgcna/c_data", TISSUE, paste0("report_data_", TISSUE, ".rds")),
  fig_dir  = "07_figures/fig_06_wgcna/b_figures",
  data_dir = "07_figures/fig_06_wgcna/c_data",
  fdr      = 0.05
)
dir.create(config$fig_dir,  recursive = TRUE, showWarnings = FALSE)
dir.create(config$data_dir, recursive = TRUE, showWarnings = FALSE)

COMPARISONS <- tribble(
  ~key,       ~label,            ~ctrl,    ~case,    ~paired,
  "Cancer",   "CRC vs CTL",      "CTL_T1", "CRC_T1", FALSE,
  "Training", "CRC+RET vs CRC",  "CRC_T1", "CRC_T2", TRUE,
  "Residual", "CRC+RET vs CTL",  "CTL_T1", "CRC_T2", FALSE
)

SEED      <- 26
N_BOOT    <- 2000    # bootstrap replicates (paired module CIs, combined-model CI)
N_PERM    <- 200     # permutations for the combined model's p-value (whole CV rerun each time)
INNER_K   <- 5       # inner CV folds (by subject) for the ridge penalty
RECOMPUTE <- FALSE   # TRUE = rerun the combined-model CV + permutations even if the cache matches
N_CORES   <- max(1, parallel::detectCores() - 1)

# --- 1: Data ----------------------------------------------------------------------
rd <- readRDS(config$bundle)
subject_col <- rd$config$subject_col
group_col   <- rd$config$group_col

module_order <- rd$module_membership %>% filter(module != "grey") %>% count(module) %>%
  arrange(desc(n)) %>% pull(module)
module_annot <- rd$ora_table %>% filter(module %in% module_order) %>%
  group_by(module) %>% slice_min(p.adjust, n = 1, with_ties = FALSE) %>% ungroup() %>%
  transmute(module, term = if_else(p.adjust < 0.05, go_display_label(ID, Description), NA_character_))

me <- rd$me_long %>%
  filter(module %in% module_order) %>%
  transmute(subject = .data[[subject_col]], group = as.character(.data[[group_col]]), module, eigengene) %>%
  distinct(subject, group, module, .keep_all = TRUE) %>%
  pivot_wider(names_from = module, values_from = eigengene)

# samples for one comparison; paired: only subjects with both time points
comp_data <- function(cmp) {
  d <- me %>% filter(group %in% c(cmp$ctrl, cmp$case)) %>% mutate(y = as.integer(group == cmp$case))
  if (cmp$paired) d <- d %>% group_by(subject) %>% filter(n_distinct(group) == 2) %>% ungroup()
  d
}

auc_of <- function(y, x) as.numeric(pROC::auc(pROC::roc(y, x, levels = c(0, 1), direction = "<", quiet = TRUE)))

# subject-level bootstrap (resample subjects; keeps pairs together)
boot_auc <- function(d, score_col, n = N_BOOT) {
  subj <- unique(d$subject)
  idx  <- split(seq_len(nrow(d)), d$subject)
  vals <- replicate(n, {
    take <- unlist(idx[sample(subj, replace = TRUE)], use.names = FALSE)
    yy <- d$y[take]
    if (length(unique(yy)) < 2) NA_real_ else auc_of(yy, d[[score_col]][take])
  })
  unname(quantile(vals, c(0.025, 0.975), na.rm = TRUE))
}

# --- 2: Per-module AUC ------------------------------------------------------------
set.seed(SEED)
roc_df <- tibble(); auc_mod <- tibble()
for (i in seq_len(nrow(COMPARISONS))) {
  cmp <- COMPARISONS[i, ]
  d <- comp_data(cmp)
  for (mod in module_order) {
    r <- pROC::roc(d$y, d[[mod]], levels = c(0, 1), direction = "<", quiet = TRUE)
    if (cmp$paired) {
      ci <- boot_auc(d, mod)
      w  <- d %>% dplyr::select(subject, group, v = all_of(mod)) %>% pivot_wider(names_from = group, values_from = v)
      p  <- wilcox.test(w[[cmp$case]], w[[cmp$ctrl]], paired = TRUE)$p.value
    } else {
      ci <- as.numeric(pROC::ci.auc(r, method = "delong"))[c(1, 3)]
      p  <- wilcox.test(d[[mod]][d$y == 1], d[[mod]][d$y == 0])$p.value
    }
    auc_mod <- bind_rows(auc_mod, tibble(comparison = cmp$key, module = mod,
                                         n_ctrl = sum(d$y == 0), n_case = sum(d$y == 1),
                                         auc = as.numeric(r$auc), ci_lo = ci[1], ci_hi = ci[2], p = p))
    # ROC drawn in the direction of the difference (AUC of that curve = max(AUC, 1 - AUC))
    lower <- as.numeric(r$auc) < 0.5
    r_dir <- if (lower) pROC::roc(d$y, d[[mod]], levels = c(0, 1), direction = ">", quiet = TRUE) else r
    roc_df <- bind_rows(roc_df, tibble(comparison = cmp$key, model = mod, lower = lower,
                                       fpr = 1 - r_dir$specificities, tpr = r_dir$sensitivities))
  }
}
auc_mod <- auc_mod %>% group_by(comparison) %>% mutate(fdr = p.adjust(p, "BH")) %>% ungroup()

# --- 3: Combined model (leave-one-subject-out CV) ------------------------------------
fit_predict <- function(x_tr, y_tr, s_tr, x_te) {
  subj  <- unique(s_tr)
  folds <- sample(rep_len(seq_len(min(INNER_K, length(subj))), length(subj)))
  foldid <- folds[match(s_tr, subj)]
  cv <- suppressWarnings(glmnet::cv.glmnet(x_tr, y_tr, family = "binomial", alpha = 0, foldid = foldid,
                                           type.measure = "deviance", standardize = TRUE))
  as.numeric(predict(cv, newx = x_te, s = "lambda.min", type = "response"))
}
loso_cv <- function(d) {
  x <- as.matrix(d[, module_order]); pred <- rep(NA_real_, nrow(d))
  for (s in unique(d$subject)) {
    te <- d$subject == s
    pred[te] <- fit_predict(x[!te, , drop = FALSE], d$y[!te], d$subject[!te], x[te, , drop = FALSE])
  }
  pred
}
permute_labels <- function(d, paired) {
  if (!paired) return(mutate(d, y = sample(y)))
  flip <- setNames(sample(c(TRUE, FALSE), n_distinct(d$subject), replace = TRUE), unique(d$subject))
  mutate(d, y = if_else(flip[subject], 1L - y, y))
}

cache_file <- file.path(config$data_dir, sprintf("fig_06c_combined_cv_%s.rds", TISSUE))
cache_key  <- list(modules = module_order, me = me, comps = COMPARISONS, n_boot = N_BOOT, n_perm = N_PERM,
                   inner_k = INNER_K, seed = SEED)
cache <- if (file.exists(cache_file) && !RECOMPUTE) readRDS(cache_file) else NULL
if (!is.null(cache) && identical(cache$key, cache_key)) {
  message("Combined model: using cached CV / permutation results (", cache_file, ")")
  comb <- cache$comb
} else {
  message(sprintf("Combined model: LOSO CV + %d permutations x %d comparisons on %d core(s)...",
                  N_PERM, nrow(COMPARISONS), N_CORES))
  comb <- map(seq_len(nrow(COMPARISONS)), function(i) {
    cmp <- COMPARISONS[i, ]
    d <- comp_data(cmp)
    set.seed(SEED + i)
    pred <- loso_cv(d)
    d_pred <- d %>% dplyr::select(subject, group, y) %>% mutate(pred = pred)
    obs <- auc_of(d_pred$y, d_pred$pred)
    ci  <- boot_auc(d_pred, "pred")
    null <- unlist(parallel::mclapply(seq_len(N_PERM), function(k) {
      set.seed(SEED * 1000 + i * 100000 + k)
      dp <- permute_labels(d, cmp$paired)
      auc_of(dp$y, loso_cv(dp))
    }, mc.cores = N_CORES))
    list(pred = d_pred, auc = obs, ci = ci, null = null,
         p = (1 + sum(null >= obs, na.rm = TRUE)) / (1 + sum(!is.na(null))))
  }) %>% set_names(COMPARISONS$key)
  saveRDS(list(key = cache_key, comb = comb), cache_file)
}

auc_comb <- imap_dfr(comb, ~ tibble(comparison = .y, module = "Combined", n_ctrl = sum(.x$pred$y == 0),
                                    n_case = sum(.x$pred$y == 1), auc = .x$auc, ci_lo = .x$ci[1],
                                    ci_hi = .x$ci[2], p = .x$p, fdr = NA_real_))
roc_df <- bind_rows(roc_df, imap_dfr(comb, function(cb, key) {
  r <- pROC::roc(cb$pred$y, cb$pred$pred, levels = c(0, 1), direction = "<", quiet = TRUE)
  tibble(comparison = key, model = "Combined", lower = FALSE, fpr = 1 - r$specificities, tpr = r$sensitivities)
}))
message(sprintf("Combined model AUC: %s", paste(sprintf("%s %.2f (perm p = %.3f)", names(comb),
                map_dbl(comb, "auc"), map_dbl(comb, "p")), collapse = "; ")))

# --- 4: Panels -------------------------------------------------------------------------
cmp_lab <- setNames(COMPARISONS$label, COMPARISONS$key)
n_lab <- auc_mod %>% distinct(comparison, n_ctrl, n_case) %>%
  mutate(strip = sprintf("%s\n(n = %d vs %d%s)", cmp_lab[comparison], n_case, n_ctrl,
                         if_else(COMPARISONS$paired[match(comparison, COMPARISONS$key)], " paired", "")))
strip_lab <- setNames(n_lab$strip, n_lab$comparison)
row_levels <- c("Combined", rev(module_order))   # top -> bottom: modules (largest first), then combined
# two-line y labels: module name over its top GO:BP term
mod_term <- module_annot$term[match(module_order, module_annot$module)]
row_lab <- c(Combined = "Combined model (CV)",
             setNames(sprintf("%s\n%s", module_order,
                              coalesce(str_trunc(mod_term, 40, ellipsis = "..."), "no GO:BP term")), module_order))
MOD_COLS <- c(setNames(module_order, module_order), Combined = "black")

auc_all <- bind_rows(auc_mod, auc_comb) %>%
  mutate(comparison = factor(comparison, levels = COMPARISONS$key),
         row = factor(module, levels = row_levels),
         sig = if_else(module == "Combined", p < 0.05, fdr < config$fdr),
         lab = sprintf("%.2f", auc))

panel_auc <- function() {
  ggplot(auc_all, aes(x = auc, y = row)) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0.5, ymax = 1.5, fill = "grey93") +   # combined row
    geom_vline(xintercept = 0.5, linetype = "dashed", linewidth = FIG_PUB$line, colour = "grey50") +
    geom_errorbarh(aes(xmin = ci_lo, xmax = ci_hi, colour = module), height = 0, linewidth = 0.5) +
    geom_point(aes(colour = module, fill = if_else(sig, module, "white"),
                   shape = if_else(module == "Combined", "Combined", "Module")), size = 1.9, stroke = 0.5) +
    geom_text(aes(x = 1.04, label = lab, fontface = if_else(sig, "bold", "plain")), hjust = 0,
              size = fig_pt(FIG_PUB$small_size)) +
    scale_colour_manual(values = MOD_COLS, guide = "none") +
    scale_fill_manual(values = c(MOD_COLS, white = "white"), guide = "none") +
    scale_shape_manual(values = c(Module = 21, Combined = 23), guide = "none") +
    scale_x_continuous(limits = c(0, 1.2), breaks = c(0, 0.25, 0.5, 0.75, 1), labels = c("0", ".25", ".5", ".75", "1"),
                       expand = c(0, 0)) +
    scale_y_discrete(labels = row_lab) +
    coord_cartesian(clip = "off") +
    facet_grid(. ~ comparison, labeller = labeller(comparison = strip_lab)) +
    labs(x = "AUC (95% CI)", y = NULL) +
    theme_fig() +
    theme(strip.background = element_blank(),
          strip.text = element_text(size = FIG_PUB$small_size, face = "bold", lineheight = 0.95),
          axis.text.y = element_text(size = FIG_PUB$small_size, colour = "black", lineheight = 0.95),
          panel.spacing.x = unit(8, "pt"), panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.2),
          plot.margin = margin(2, 6, 2, 2))
}

panel_roc <- function() {
  df <- roc_df %>% mutate(comparison = factor(comparison, levels = COMPARISONS$key),
                          model = factor(model, levels = c(module_order, "Combined"))) %>%
    arrange(model, tpr, fpr)
  lab <- auc_comb %>% mutate(comparison = factor(comparison, levels = COMPARISONS$key),
                             label = sprintf("Combined (CV)\nAUC %.2f [%.2f, %.2f]\nperm. p %s", auc, ci_lo, ci_hi,
                                             if_else(p < 0.001, "< 0.001", sprintf("= %.3f", p))))
  ggplot(df, aes(fpr, tpr, colour = model)) +
    geom_abline(linetype = "dashed", linewidth = FIG_PUB$line, colour = "grey60") +
    geom_step(data = filter(df, model != "Combined"), aes(linetype = lower), linewidth = 0.35, alpha = 0.85,
              direction = "hv") +
    scale_linetype_manual(values = c(`FALSE` = "solid", `TRUE` = "22"), guide = "none") +
    geom_step(data = filter(df, model == "Combined"), linewidth = 0.8, direction = "hv") +
    geom_text(data = lab, aes(x = 0.98, y = 0.03, label = label), inherit.aes = FALSE, hjust = 1, vjust = 0,
              size = fig_pt(5.5), lineheight = 0.95) +
    scale_colour_manual(values = MOD_COLS, breaks = c(module_order, "Combined"),
                        labels = c(module_order, "Combined (CV)"), name = NULL) +
    scale_x_continuous(breaks = c(0, 0.5, 1), labels = c("0", ".5", "1"), expand = c(0.01, 0.01)) +
    scale_y_continuous(breaks = c(0, 0.5, 1), labels = c("0", ".5", "1"), expand = c(0.01, 0.01)) +
    coord_equal() +
    facet_grid(. ~ comparison, labeller = labeller(comparison = cmp_lab)) +
    labs(x = "1 \u2212 specificity", y = "Sensitivity") +
    guides(colour = guide_legend(nrow = 1, override.aes = list(linewidth = 0.8))) +
    theme_fig() +
    theme(strip.background = element_blank(), strip.text = element_text(size = FIG_PUB$small_size, face = "bold"),
          legend.position = "bottom", legend.text = element_text(size = FIG_PUB$small_size),
          legend.key.width = unit(10, "pt"), legend.margin = margin(0, 0, 0, 0),
          legend.box.margin = margin(-4, 0, 0, 0), panel.spacing.x = unit(10, "pt"))
}

# --- 5: Assemble + save --------------------------------------------------------------------
W   <- FIG_PUB$width
h_a <- FIG_PUB$strip_h + 0.55 + (length(module_order) + 1) * 0.26   # two-line row labels
h_b <- FIG_PUB$strip_h + 2.75
a <- fig_with_title(panel_auc(), "a", "Module discrimination (AUC)",
                    sprintf("%s module eigengenes; AUC > 0.5 = higher in the first group named; filled = FDR < 0.05 (modules, BH within comparison) or permutation p < 0.05 (combined); CI: DeLong (independent) or subject bootstrap (paired)",
                            str_to_title(TISSUE)),
                    W, h_a)
b <- fig_with_title(panel_roc(), "b", "ROC curves",
                    sprintf("Thin lines: single modules (in-sample), drawn in the direction of the difference (dashed = lower in the first group); black: ridge logistic model of all modules, leave-one-subject-out CV, %d permutations",
                            N_PERM),
                    W, h_b)
fig <- plot_grid(a, b, ncol = 1, rel_heights = c(h_a, h_b))
fig_save(fig, file.path(config$fig_dir, sprintf("fig_06c_wgcna_auc_%s", TISSUE)), W, h_a + h_b)

write_xlsx(list(
  README = tibble(Note = c(
    sprintf("Figure 6c (%s): module eigengene ROC / AUC. AUC > 0.5 = eigengene higher in the first group named (CRC_T1 vs CTL; CRC_T2 vs CRC_T1; CRC_T2 vs CTL).", TISSUE),
    "AUC: per module, in-sample (pROC). ci_lo/ci_hi: DeLong (independent groups) or subject-level bootstrap (paired; subjects with both time points only). p: Wilcoxon rank-sum (independent) or signed-rank (paired); fdr: BH across modules within comparison.",
    sprintf("Combined: ridge logistic regression (glmnet alpha = 0) on all module eigengenes; lambda by inner %d-fold CV by subject; leave-one-subject-out CV; AUC of out-of-fold predictions; CI subject bootstrap (%d); p permutation (%d; labels shuffled, or flipped within subject when paired).",
            INNER_K, N_BOOT, N_PERM),
    "Caveats: small n (wide CIs); single-module AUCs are in-sample; muscle group comparisons with CTL are confounded with biopsy method.",
    paste("Generated by fig_06c_FINAL.R on", Sys.Date()))),
  AUC = auc_all %>% transmute(comparison = cmp_lab[as.character(comparison)], module, n_case, n_ctrl, auc, ci_lo, ci_hi, p, fdr, sig),
  Combined_OOF_predictions = imap_dfr(comb, ~ .x$pred %>% mutate(comparison = cmp_lab[.y]) %>% relocate(comparison)),
  ROC = roc_df %>% mutate(comparison = cmp_lab[comparison])
), file.path(config$data_dir, sprintf("fig_06c_auc_%s.xlsx", TISSUE)))

message("Done. Figure 6c written to ", file.path(config$fig_dir, sprintf("fig_06c_wgcna_auc_%s.pdf", TISSUE)))

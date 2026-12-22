# =============================================================================
# 03_reversal_swap_null_muscle.R
# Sensitivity analysis: is the reversal of the cancer signature with training
# stronger than the coupling between the two contrasts produces on its own?
#
# WHY: the two reversal contrasts share a term with opposite signs
#   Cancer   = CRC_T1 - CTL_T1
#   Training = CRC_T2 - CRC_T1
# Noise in a protein's CRC_T1 mean enters Cancer as +e and Training as -e, so
# even with NO training effect, logFC_Cancer and logFC_Training are pulled
# toward a negative correlation and proteins look "reversed" more often than
# chance. Selecting the cancer signature on the same noisy CRC_T1 values adds
# to it. Comparing reversal statistics against 0 (or 50% reversed) overstates
# the reversal.
#
# NULL: within-participant pre/post label swap. With no training effect, a
# participant's CRC_T1 and CRC_T2 samples are exchangeable. For each
# participant with both samples, keep or swap their labels; CTL samples and
# participants with only one timepoint never move. Every relabelling is
# analysed exactly like the real data -- both contrasts refit, the cancer
# signature re-selected, fry re-run -- so the null keeps the coupling (and the
# within-person correlation, blood_pct values and group sizes) and only
# removes a real training effect. With 10 paired participants there are
# 2^10 = 1,024 relabellings: all are enumerated, so p-values are exact
# (smallest possible = 1/1,024). The unswapped labelling is one of them (row 1).
#
# STATISTICS (each recomputed on every relabelling; reversal direction in []):
#   rho_logFC     Spearman rho, logFC Cancer vs logFC Training, all proteins [more negative]
#   r_t           Pearson r, moderated t Cancer vs Training (06_fry "circularity" r) [more negative]
#   per signature criterion (Pi < 0.05 and p < 0.05 in Cancer, as in 06_fry):
#     n_sig          proteins in the cancer signature
#     prop_reversed  share of the signature whose Training logFC has the opposite sign [higher]
#     n_reversed     number of those proteins [higher]
#     fry_up/down    fry on Training for the up / down signature sets; score =
#                    -log10 p, signed + when fry's direction is the reversal
#                    direction (up set Down, down set Up) [higher]
#   One-sided exact p = share of relabellings at least as extreme as observed.
#
# MODELS (same as the pipeline):
#   protein level -- limma on the NORMALIZED data (03_differential_abundance
#     muscle "cv" model): ~ 0 + cancer_time + blood_pct, participant blocked
#     (duplicateCorrelation); Pi = p^|logFC|
#   fry -- on the IMPUTED data, same design and blocking (06_fry)
#   The within-participant correlations are estimated once on the real labels
#   and held fixed across relabellings (re-estimating them each time is far
#   slower and changes them little).
#
# A significant result means the reversal pattern is stronger than coupling
# alone produces. It does not show that training targets cancer-affected
# proteins specifically: the swap removes ANY training effect.
#
# CAVEAT -- leakage of a real training effect into the null. The swap null is
# exact under "no training effect". When training does change many proteins,
# a swapped participant's post-training sample lands in the CRC group, so
# Cancer* absorbs part of the training effect and Training* flips sign; the
# more participants swapped, the more "reversed" a relabelling looks for that
# reason alone (see Null_by_n_swapped). So the script also reports an
# ANALYTIC coupling benchmark that does not depend on relabelling: from the
# fitted model, the correlation between the Cancer and Training estimates is
# the same for every protein (shared CRC_T1 term), which gives the covariance
# / correlation of logFC across proteins expected from shared noise alone.
# Compare the observed values with both benchmarks.
#
# OUTPUTS
#   99_sensitivity_analysis/c_data/reversal_swap_null/
#     reversal_swap_null_muscle.xlsx  README, Summary, Coupling_Benchmark,
#                                     Null_by_n_swapped, Null_Distribution, Validation
#     reversal_swap_null_muscle.rds   everything above + config
#   99_sensitivity_analysis/b_reports/reversal_swap_null/
#     reversal_swap_null_muscle.pdf/png  null distribution per statistic, observed marked
# =============================================================================

# --- 0: Setup ----------------------------------------------------------------
setwd(rprojroot::find_rstudio_root_file())
if (!requireNamespace("pacman", quietly = TRUE)) install.packages("pacman")
if (!requireNamespace("limma", quietly = TRUE)) BiocManager::install("limma")
pacman::p_load(readxl, dplyr, tidyr, tibble, purrr, ggplot2, writexl)
library(limma)

source("07_figures/a_scripts/00_theme.R")   # colors, theme_fig(), FIG_PUB

# --- 1: Config ---------------------------------------------------------------
config <- list(
  norm_rds   = "01_normalization/c_data/muscle/02_normalized_data_muscle.RDS",   # protein-level fits (as 03 DA)
  imp_rds    = "02_imputation/c_data/muscle/muscle_imputed_dalist.RDS",          # fry (as 06_fry)
  limma_xlsx = "03_differential_abundance/c_data/muscle/limma_results_all_muscle_cv.xlsx",  # validation only
  data_dir   = "99_sensitivity_analysis/c_data/reversal_swap_null",
  report_dir = "99_sensitivity_analysis/b_reports/reversal_swap_null",
  group_col  = "cancer_time",
  block_col  = "pid",
  covariate  = "blood_pct",
  levels     = c("CTL_T1", "CRC_T1", "CRC_T2"),
  sig_cols   = c(pival = "Pi.Val", pvalue = "P.Value"),   # cancer-signature criteria (06_fry)
  sig_thresh = 0.05,
  min_set_size = 5,          # fry not run on smaller sets (06_fry)
  max_exact_pairs = 14,      # above this, sample n_random relabellings instead of all 2^n
  n_random   = 5000,
  seed       = 26
)
dir.create(config$data_dir,   recursive = TRUE, showWarnings = FALSE)
dir.create(config$report_dir, recursive = TRUE, showWarnings = FALSE)

# --- 2: Data -----------------------------------------------------------------
dal_norm <- readRDS(config$norm_rds)
dal_imp  <- readRDS(config$imp_rds)
meta     <- dal_norm$metadata
expr_n   <- as.matrix(dal_norm$data)
expr_i   <- as.matrix(dal_imp$data)

stopifnot(identical(colnames(expr_n), meta$sample_id),
          identical(colnames(expr_i), meta$sample_id),
          identical(rownames(expr_n), rownames(expr_i)),
          all(meta[[config$group_col]] %in% config$levels),
          !anyNA(meta[[config$covariate]]))
if (any(!is.finite(expr_i))) stop("Imputed matrix has missing values -- fry needs a complete matrix.")

grp0  <- as.character(meta[[config$group_col]])
block <- meta[[config$block_col]]
covar <- meta[[config$covariate]]

# participants with both a CRC_T1 and a CRC_T2 sample -- the only ones whose labels can swap
crc    <- meta[grp0 %in% c("CRC_T1", "CRC_T2"), ]
paired <- names(which(table(crc[[config$block_col]]) == 2))
stopifnot(all(tapply(crc[[config$group_col]], crc[[config$block_col]],
                     function(g) length(g) < 2 || setequal(g, c("CRC_T1", "CRC_T2")))))
message(sprintf("Samples: %s | paired participants: %d (labels swappable); unpaired CRC samples: %d (fixed)",
                paste(sprintf("%s %d", names(table(grp0)), table(grp0)), collapse = ", "),
                length(paired), sum(!crc[[config$block_col]] %in% paired)))

# --- 3: Design helpers and fixed within-participant correlations ---------------
make_design <- function(grp) {
  g <- factor(grp, levels = config$levels)
  d <- model.matrix(~ 0 + g + covar)
  colnames(d) <- c(config$levels, config$covariate)
  d
}
contrast_mat <- function(d) makeContrasts(Cancer   = CRC_T1 - CTL_T1,
                                          Training = CRC_T2 - CRC_T1, levels = d)

d0    <- make_design(grp0)
rho_n <- duplicateCorrelation(expr_n, d0, block = block)$consensus.correlation
rho_i <- duplicateCorrelation(expr_i, d0, block = block)$consensus.correlation
message(sprintf("Within-participant correlation (held fixed): normalized %.3f, imputed %.3f", rho_n, rho_i))

# --- 4: One relabelling -> all statistics ------------------------------------------
fit_proteins <- function(grp) {
  d   <- make_design(grp)
  fit <- lmFit(expr_n, d, block = block, correlation = rho_n) |>
    contrasts.fit(contrast_mat(d)) |> eBayes()
  tt <- function(ctr) {
    x <- topTable(fit, coef = ctr, number = Inf, sort.by = "none")
    tibble(uniprot = rownames(x), logFC = x$logFC, t = x$t, P.Value = x$P.Value,
           Pi.Val = x$P.Value^abs(x$logFC))
  }
  list(Cancer = tt("Cancer"), Training = tt("Training"))
}

fry_set <- function(ids, d, cm, expected) {
  if (length(ids) < config$min_set_size) return(c(p = NA_real_, dir = NA_real_, score = NA_real_))
  r <- fry(expr_i, index = list(set = match(ids, rownames(expr_i))), design = d,
           contrast = cm[, "Training"], block = block, correlation = rho_i)
  rev <- r$Direction[1] == expected
  c(p = r$PValue[1], dir = as.numeric(rev), score = (if (rev) 1 else -1) * -log10(r$PValue[1]))
}

relabel_stats <- function(grp) {
  pr <- fit_proteins(grp)
  lc <- pr$Cancer$logFC; lt <- pr$Training$logFC
  out <- c(rho_logFC = cor(lc, lt, method = "spearman"),
           r_t       = cor(pr$Cancer$t, pr$Training$t))
  d  <- make_design(grp); cm <- contrast_mat(d)
  for (tag in names(config$sig_cols)) {
    sig <- pr$Cancer[[config$sig_cols[[tag]]]] < config$sig_thresh
    rev <- sig & sign(lc) != sign(lt)
    up  <- pr$Cancer$uniprot[sig & lc > 0]
    dn  <- pr$Cancer$uniprot[sig & lc < 0]
    f_up <- fry_set(up, d, cm, expected = "Down")   # up in CRC -> reversal = down with training
    f_dn <- fry_set(dn, d, cm, expected = "Up")
    out <- c(out, setNames(c(sum(sig), mean(rev[sig]), sum(rev),
                             f_up[["p"]], f_up[["score"]], f_dn[["p"]], f_dn[["score"]]),
                           paste0(tag, "_", c("n_sig", "prop_reversed", "n_reversed",
                                              "fry_up_p", "fry_up_score", "fry_down_p", "fry_down_score"))))
  }
  out
}

# --- 5: Enumerate relabellings ---------------------------------------------------------
n_pairs <- length(paired)
if (n_pairs <= config$max_exact_pairs) {
  swaps <- as.matrix(expand.grid(rep(list(c(FALSE, TRUE)), n_pairs)))   # row 1 = no swaps
  exact <- TRUE
} else {
  set.seed(config$seed)
  swaps <- rbind(rep(FALSE, n_pairs),
                 matrix(sample(c(FALSE, TRUE), (config$n_random - 1) * n_pairs, replace = TRUE),
                        ncol = n_pairs))
  exact <- FALSE
}
colnames(swaps) <- paired
message(sprintf("Running %s relabellings (%s)...", format(nrow(swaps), big.mark = ","),
                if (exact) "all, exact" else "random sample"))

t0 <- Sys.time()
null <- map_dfr(seq_len(nrow(swaps)), function(i) {
  flip <- block %in% paired[swaps[i, ]]
  grp  <- grp0
  grp[flip] <- ifelse(grp[flip] == "CRC_T1", "CRC_T2", "CRC_T1")
  if (i %% 128 == 0) message(sprintf("  %d / %d", i, nrow(swaps)))
  as_tibble_row(c(relabelling = i, n_swapped = sum(swaps[i, ]), relabel_stats(grp)))
}) %>%
  mutate(swapped_participants = apply(swaps, 1, function(s) paste(paired[s], collapse = ";")),
         .after = n_swapped)
message(sprintf("Done in %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins"))))

obs <- null[1, ]   # unswapped labels

# --- 6: Summary: observed vs null, exact one-sided p ----------------------------------------
STATS <- tribble(
  ~stat,                    ~label,                                          ~tail,
  "rho_logFC",              "Spearman rho, logFC Cancer vs Training",        "lower",
  "r_t",                    "Pearson r, t Cancer vs Training",               "lower",
  "pival_prop_reversed",    "Pi signature: share reversed",                  "upper",
  "pival_n_reversed",       "Pi signature: n reversed",                      "upper",
  "pival_fry_up_score",     "Pi signature up set: fry score",                "upper",
  "pival_fry_down_score",   "Pi signature down set: fry score",              "upper",
  "pvalue_prop_reversed",   "p signature: share reversed",                   "upper",
  "pvalue_n_reversed",      "p signature: n reversed",                       "upper",
  "pvalue_fry_up_score",    "p signature up set: fry score",                 "upper",
  "pvalue_fry_down_score",  "p signature down set: fry score",               "upper"
)

# p_reversal: share of relabellings at least as reversed as observed (the test).
# p_opposite: share at least as far the other way (observed LESS reversed
# than the null -- e.g. training moving proteins further in the cancer direction).
summary_tbl <- pmap_dfr(STATS, function(stat, label, tail) {
  v  <- null[[stat]]; v <- v[!is.na(v)]; o <- obs[[stat]]
  more_rev <- if (tail == "lower") v <= o else v >= o
  less_rev <- if (tail == "lower") v >= o else v <= o
  tibble(stat, label, observed = o,
         null_median = median(v), null_lo95 = unname(quantile(v, 0.025)),
         null_hi95 = unname(quantile(v, 0.975)),
         p_reversal = if (is.na(o)) NA_real_ else mean(more_rev),
         p_opposite = if (is.na(o)) NA_real_ else mean(less_rev),
         reversal_direction = if (tail == "lower") "more negative" else "higher",
         n_valid = length(v))
})

message("\nObserved vs within-participant swap null:")
print(summary_tbl %>% mutate(across(where(is.numeric), ~ signif(.x, 3))), n = Inf, width = 200)
message(sprintf("Signature sizes (observed): Pi %d, p %d proteins",
                obs$pival_n_sig, obs$pvalue_n_sig))

# Null by number of participants swapped -- shows any leakage of a real
# training effect (null drifting towards "reversed" as more are swapped)
null_by_swaps <- null %>%
  group_by(n_swapped) %>%
  summarise(n_relabellings = n(),
            across(all_of(STATS$stat), ~ median(.x, na.rm = TRUE), .names = "median_{.col}"),
            .groups = "drop")
message("\nNull median by number of participants swapped (leakage check):")
print(null_by_swaps %>% dplyr::select(n_swapped, n_relabellings, median_rho_logFC,
                                      median_pival_prop_reversed, median_pvalue_prop_reversed) %>%
        mutate(across(where(is.double), ~ round(.x, 3))))

# --- 6b: Analytic coupling benchmark (no relabelling) -----------------------------------------
# The Cancer and Training estimates of one protein share the CRC_T1 term, so
# their sampling covariance is fixed by the design: cov = r_est * se_C * se_T,
# with r_est the same for every protein (from the unscaled coefficient
# covariance; it varies slightly for proteins with missing values -- the
# complete-data value is used). Summed over proteins, that is the covariance
# of logFC expected from shared noise alone; observed minus expected
# estimates the covariance of the TRUE effects (< 0 = reversal, > 0 =
# training moves proteins further in the cancer direction).
coupling_benchmark <- local({
  d   <- make_design(grp0)
  fit <- lmFit(expr_n, d, block = block, correlation = rho_n) |>
    contrasts.fit(contrast_mat(d)) |> eBayes()
  U     <- fit$cov.coefficients
  r_est <- U["Cancer", "Training"] / sqrt(U["Cancer", "Cancer"] * U["Training", "Training"])
  lc <- fit$coefficients[, "Cancer"]; lt <- fit$coefficients[, "Training"]
  nc <- fit$s2.post * fit$stdev.unscaled[, "Cancer"]^2      # per-protein noise variance of logFC
  nt <- fit$s2.post * fit$stdev.unscaled[, "Training"]^2
  noise_cov <- mean(r_est * sqrt(nc * nt))
  tibble(
    quantity = c("Estimator correlation, Cancer vs Training (per protein, from design)",
                 "Observed covariance of logFC across proteins",
                 "Covariance expected from shared-noise coupling alone",
                 "Observed - expected (covariance of true effects; < 0 = reversal)",
                 "Observed Pearson r of logFC across proteins",
                 "Pearson r expected from coupling alone",
                 "Share of Cancer logFC variance that is noise",
                 "Share of Training logFC variance that is noise"),
    value = c(r_est, cov(lc, lt), noise_cov, cov(lc, lt) - noise_cov,
              cor(lc, lt), noise_cov / sqrt(var(lc) * var(lt)),
              mean(nc) / var(lc), mean(nt) / var(lt)))
})
message("\nAnalytic coupling benchmark:")
print(coupling_benchmark %>% mutate(value = signif(value, 3)), width = 200)

# --- 7: Validation: unswapped fit vs the saved DA results ----------------------------------
saved <- map(set_names(c("Cancer", "Training")), ~ read_excel(config$limma_xlsx, sheet = .x))
mine  <- fit_proteins(grp0)
validation <- imap_dfr(saved, function(s, ctr) {
  m <- mine[[ctr]][match(s$uniprot, mine[[ctr]]$uniprot), ]
  tibble(contrast = ctr,
         max_abs_diff_logFC = max(abs(m$logFC - s$logFC)),
         cor_t              = cor(m$t, s$t),
         max_abs_diff_p     = max(abs(m$P.Value - s$P.Value)),
         n_p05_refit = sum(m$P.Value < 0.05), n_p05_saved = sum(s$P.Value < 0.05),
         n_pi05_refit = sum(m$Pi.Val < 0.05), n_pi05_saved = sum(s$Pi.Val < 0.05))
})
message("\nValidation (unswapped refit vs limma_results_all_muscle_cv.xlsx):")
print(validation)

# --- 8: Figure ------------------------------------------------------------------------
plot_df <- null %>%
  dplyr::select(relabelling, all_of(STATS$stat)) %>%
  pivot_longer(-relabelling, names_to = "stat", values_to = "value") %>%
  filter(!is.na(value)) %>%
  left_join(STATS, by = "stat") %>%
  mutate(label = factor(label, levels = STATS$label))
obs_df <- summary_tbl %>% filter(!is.na(observed)) %>%
  mutate(label = factor(label, levels = STATS$label),
         lab   = sprintf("obs %s\np = %s", signif(observed, 3),
                         ifelse(p_reversal < 0.001, "< 0.001", sprintf("%.3f", p_reversal))))

p_null <- ggplot(plot_df, aes(value)) +
  geom_histogram(bins = 40, fill = "grey75", colour = NA) +
  geom_vline(data = obs_df, aes(xintercept = null_median), linetype = "dashed", colour = "grey35",
             linewidth = 0.3) +
  geom_vline(data = obs_df, aes(xintercept = observed), colour = colors$red, linewidth = 0.6) +
  geom_text(data = obs_df, aes(x = observed, y = Inf, label = lab), hjust = -0.05, vjust = 1.2,
            size = fig_pt(FIG_PUB$small_size), colour = colors$red, lineheight = 0.9) +
  facet_wrap(~ label, scales = "free", ncol = 2) +
  labs(x = NULL, y = "Relabellings",
       title = "Reversal vs within-participant pre/post swap null (muscle)",
       subtitle = sprintf("%s relabellings of %d paired participants%s; red = observed, dashed = null median; one-sided p in the reversal direction",
                          format(nrow(swaps), big.mark = ","), n_pairs, if (exact) " (all, exact)" else "")) +
  theme_fig() +
  theme(strip.text = element_text(size = FIG_PUB$small_size, face = "bold"),
        plot.title = element_text(size = FIG_PUB$title_size, face = "bold"),
        plot.subtitle = element_text(size = FIG_PUB$small_size, colour = colors$gray_dark))

stem <- file.path(config$report_dir, "reversal_swap_null_muscle")
ggsave(paste0(stem, ".pdf"), p_null, width = FIG_PUB$width, height = 8.5, units = "in", device = cairo_pdf)
ggsave(paste0(stem, ".png"), p_null, width = FIG_PUB$width, height = 8.5, units = "in", dpi = 300, bg = "white")

# --- 9: Save ------------------------------------------------------------------------------
readme <- tibble(Note = c(
  "Within-participant pre/post label-swap null for the reversal of the cancer signature with training (muscle).",
  "Cancer = CRC_T1 - CTL_T1 and Training = CRC_T2 - CRC_T1 share CRC_T1 with opposite signs, so noise alone makes them look reversed. The null keeps that coupling and removes any real training effect.",
  sprintf("Each relabelling keeps or swaps the CRC_T1/CRC_T2 labels of the %d participants with both samples (CTL and unpaired samples fixed); %s. Relabelling 1 = observed (no swaps).",
          n_pairs, if (exact) sprintf("all %d relabellings enumerated, so p-values are exact", nrow(swaps)) else sprintf("%d random relabellings", nrow(swaps))),
  sprintf("Protein level: limma on the normalized data, ~ 0 + cancer_time + blood_pct, participant blocked (correlation %.3f, fixed); Pi = p^|logFC|. fry: imputed data, same design (correlation %.3f, fixed).", rho_n, rho_i),
  "Each relabelling refits both contrasts, re-selects the cancer signature (Pi < 0.05 or p < 0.05 in Cancer) and re-runs fry, exactly as for the real data.",
  "rho_logFC / r_t: correlation of Cancer vs Training logFC / t across all proteins (reversal = more negative). prop_reversed / n_reversed: signature proteins with opposite-sign Training logFC (reversal = higher). fry score: -log10 fry p, + when the set moves in the reversal direction (up set Down, down set Up), - otherwise (reversal = higher).",
  "p_reversal: one-sided, share of relabellings at least as reversed as observed (includes the observed labelling) -- the test. p_opposite: share at least as far in the other direction (observed LESS reversed than the null). null_lo95 / null_hi95: central 95% of the null.",
  "Leakage: the null is exact under no training effect. A real training effect leaks in -- the more participants a relabelling swaps, the more reversed it looks (Null_by_n_swapped). Coupling_Benchmark gives a relabelling-free benchmark: the covariance / correlation of Cancer vs Training logFC expected from shared noise alone, from the fitted model.",
  "A significant result = reversal stronger than coupling alone produces; it does not show that training targets cancer-affected proteins specifically.",
  "Validation: the unswapped refit vs the saved DA results (small p differences can come from limma version differences; logFC should match exactly).",
  paste("Generated by 03_reversal_swap_null_muscle.R on", Sys.Date())))

write_xlsx(list(README = readme, Summary = summary_tbl, Coupling_Benchmark = coupling_benchmark,
                Null_by_n_swapped = null_by_swaps, Null_Distribution = null, Validation = validation),
           file.path(config$data_dir, "reversal_swap_null_muscle.xlsx"))
saveRDS(list(config = config, paired = paired, swaps = swaps, null = null, observed = obs,
             summary = summary_tbl, coupling_benchmark = coupling_benchmark, null_by_swaps = null_by_swaps,
             validation = validation, rho = c(normalized = rho_n, imputed = rho_i)),
        file.path(config$data_dir, "reversal_swap_null_muscle.rds"))

message("\nWritten: ", file.path(config$data_dir, "reversal_swap_null_muscle.xlsx"), "; ", stem, ".pdf")

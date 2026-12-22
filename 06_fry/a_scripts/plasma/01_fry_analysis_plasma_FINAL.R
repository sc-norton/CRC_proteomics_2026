## =============================================================================
## 06_fry_reversal_signature_plasma_SURV.R
##
## Empirical signature-set fry() reversal test, adapted from colleague's
## panel_C_fry.R structure to your SURV/CTL design and proteoDA pipeline.
##
## Departs from the curated-database version (Hallmark/Reactome/GO:BP tested
## independently per contrast) in favor of:
##   1. Define Up/Down signature sets from proteins significant in the SOURCE
##      contrast (Baseline_SURVvCTL) -- i.e. the cancer dysregulation signature
##   2. Run fry() ONCE, on the TEST contrast (Training_SURV), against those
##      sets -- a single hypothesis test with a pre-specified expected
##      direction, rather than two independent fry() calls compared post-hoc
##   3. Report a circularity diagnostic: cor(t_source, t_test) across all
##      proteins, quantifying how much the source/test contrasts already
##      share variance before fry() is even run
##   4. Identify "driving proteins" within each signature set whose individual
##      t-statistic in the test contrast moves in the expected direction, and
##      run leading-edge ORA on that subset
##
## SIGNIFICANCE-CRITERION COMPARISON: steps 4-7 run once per entry in
## config$sig_cols (default Pi.Val AND P.Value, both < sig_thresh), so the
## signature sets -- and therefore the fry result -- can be compared between
## criteria. Every output carries a _<tag> suffix (_pival / _pvalue). The
## primary criterion (config$primary_sig_col) is ALSO written under the
## original unsuffixed file names so downstream scripts keep working.
## Section 8 writes report figures to report_dir:
##   fry_barcode_plasma_<tag>.pdf/png        -- running-ES barcode per criterion
##   fry_reversal_comparison_plasma.pdf/png  -- side-by-side comparison
##
## NOTE ON ASSUMPTIONS -- verify against your actual objects before trusting
## output. Anything marked >>> VERIFY <<< is inferred from pipeline convention.
## =============================================================================
setwd(rprojroot::find_rstudio_root_file())
getwd()

pacman::p_load(
  limma, proteoDA, dplyr, tidyr, purrr, tibble, readr, readxl,
  writexl, stringr, clusterProfiler, ggplot2, patchwork, scales
)

source("07_figures/a_scripts/00_theme.R")   # colors, theme_cr()

set.seed(26)

## -----------------------------------------------------------------------
## 0. Config
## -----------------------------------------------------------------------

config <- list(
  paths = list(
    imp_dal_rds    = "02_imputation/c_data/plasma/plasma_imputed_dalist.RDS",
    limma_xlsx = "03_differential_abundance/c_data/plasma/limma_results_all_plasma.xlsx",   # plasma DA (no covariate)
    out_dir    = "06_fry/c_data/plasma/fry_reversal",
    report_dir = "06_fry/b_reports/plasma/fry_reversal"
  ),
  universe_n = 1958,
  # Significance criteria to compare -- names are the file-suffix tags.
  # Each defines its own Up/Down signature sets from the SOURCE contrast.
  sig_cols        = c(pival = "Pi.Val", pvalue = "P.Value"),
  primary_sig_col = "Pi.Val",   # also written under the original unsuffixed names
  sig_thresh = 0.05,
  min_set_size = 5,
  source_contrast = "Cancer",   # defines the cancer dysregulation signature
  test_contrast   = "Training",       # where reversal is tested (POST vs PRE)
  contrast_labels = c(
    Cancer   = "CRC vs CTL",
    Residual = "CRC+RET vs CTL",
    Training = "CRC+RET vs CRC"
  ),
  block_col = "pid"   # >>> VERIFY <<< sample-level pairing variable
)

dir.create(config$paths$out_dir,    recursive = TRUE, showWarnings = FALSE)
dir.create(config$paths$report_dir, recursive = TRUE, showWarnings = FALSE)

build_output_path <- function(dir, filename) file.path(dir, filename)

## "fry_reversal_signature_plasma.csv" -> "fry_reversal_signature_plasma_pival.csv"
add_tag <- function(filename, tag) {
  sub("(\\.[A-Za-z]+)$", paste0("_", tag, "\\1"), filename)
}

## -----------------------------------------------------------------------
## 1. Load DAList, expression matrix, and per-contrast result tables
## -----------------------------------------------------------------------

dal <- readRDS(config$paths$imp_dal_rds)

expr_mat <- as.matrix(dal$data)   # >>> VERIFY <<< rows = uniprot, cols = samples


n_na <- sum(!is.finite(expr_mat))
if (n_na > 0) {
  stop(sprintf(
    "expr_mat has %d non-finite values. fry() requires a complete matrix -- point config$paths$imputed_rds at the missForest output.",
    n_na
  ))
}

## Per-contrast result tables carrying t-statistic, logFC, and Pi.Val, keyed
## on the same uniprot used as expr_mat rownames. Sheets 11-13 = SURV
## contrasts per your file convention.
res_source <- read_excel(config$paths$limma_xlsx, sheet = "Cancer")
res_test   <- read_excel(config$paths$limma_xlsx, sheet = "Training")

stopifnot(all(c("uniprot", "gene", "logFC", "t", unname(config$sig_cols)) %in% names(res_source)))

## -----------------------------------------------------------------------
## 2. Design, contrasts, duplicateCorrelation (double pass, per convention)
## -----------------------------------------------------------------------

meta <- dal$metadata
stopifnot(identical(colnames(expr_mat), meta$sample_id))  # >>> VERIFY <<< actual sample-id column name

meta$cancer_time <- factor(meta$cancer_time,            # >>> VERIFY <<< matches your WGCNA three-level factor convention
                           levels = c("CTL_T1", "CRC_T1", "CRC_T2"))
design <- model.matrix(~ 0 + cancer_time, data = meta)   # plasma DA has no blood covariate
colnames(design) <- gsub("^cancer_time", "", colnames(design))

block_id <- meta[[config$block_col]]

## Double duplicateCorrelation pass for stability, consistent with the
## primary DA model -- do not collapse this to a single pass.
corfit <- duplicateCorrelation(expr_mat, design, block = block_id)
cor_consensus <- corfit$consensus.correlation
message(sprintf("Within-subject consensus correlation (2-pass): %.4f", cor_consensus))

cm <- makeContrasts(
  Cancer   = CRC_T1 - CTL_T1,
  Residual = CRC_T2 - CTL_T1,
  Training = CRC_T2 - CRC_T1,
  levels = design
)

## -----------------------------------------------------------------------
## 3. Circularity diagnostic
##
## cor(t_source, t_test) across ALL proteins (not just the signature set)
## quantifies how much the two contrasts already share variance before any
## selection happens. Report this alongside the fry result -- it's the
## quantitative version of the "hypothesis-driven, not unbiased" caveat.
## (Independent of the significance criterion -- computed once.)
## -----------------------------------------------------------------------

t_join <- res_source %>%
  dplyr::select(uniprot, t_source = t) %>%
  inner_join(res_test %>% dplyr::select(uniprot, t_test = t), by = "uniprot") %>%
  filter(uniprot %in% rownames(expr_mat))

circ_r <- stats::cor(t_join$t_source, t_join$t_test, use = "complete.obs")
message(sprintf("Circularity: r(t_%s, t_%s) = %.3f",
                config$source_contrast, config$test_contrast, circ_r))

## -----------------------------------------------------------------------
## 4-7. Signature sets -> fry -> driving proteins -> leading-edge ORA,
##      once per significance criterion
## -----------------------------------------------------------------------

run_fry_set <- function(idx, set_name, expected_direction) {
  if (length(idx) < config$min_set_size) {
    return(tibble(
      set = set_name, n = length(idx), direction = NA_character_,
      PValue = NA_real_, PValue.Mixed = NA_real_,
      expected = expected_direction, consistent = NA
    ))
  }
  res <- fry(
    expr_mat, index = idx, design = design,
    contrast = cm[, config$test_contrast],
    block = block_id, correlation = cor_consensus
  )
  tibble(
    set = set_name, n = length(idx), direction = res$Direction[1],
    PValue = res$PValue[1], PValue.Mixed = res$PValue.Mixed[1],
    expected = expected_direction, consistent = res$Direction[1] == expected_direction
  )
}

run_reversal <- function(sig_col, tag) {
  message(sprintf("\n--- Signature criterion: %s < %.2f (_%s) ---", sig_col, config$sig_thresh, tag))

  ## ---- 4. Define signature sets from the SOURCE contrast ----
  sig_source <- res_source %>%
    filter(.data[[sig_col]] < config$sig_thresh,
           uniprot %in% rownames(expr_mat))

  sets <- list(
    up_ids   = sig_source$uniprot[sig_source$logFC > 0],
    down_ids = sig_source$uniprot[sig_source$logFC < 0]
  )
  sets$up   <- match(sets$up_ids,   rownames(expr_mat))
  sets$down <- match(sets$down_ids, rownames(expr_mat))

  message(sprintf(
    "%s signature (%s < %.2f): up = %d, down = %d",
    config$source_contrast, sig_col, config$sig_thresh,
    length(sets$up), length(sets$down)
  ))

  ## ---- 5. Run fry() once on the TEST contrast, against pre-specified direction ----
  ## Reversal logic: a protein UP at baseline (cancer > control) is expected
  ## to move DOWN during training if exercise reverses dysregulation, and vice
  ## versa. This is a single hypothesis test per set, not a post-hoc comparison
  ## of two independently-estimated Direction calls.
  ## A protein set UP at baseline: full reversal in training looks like Down;
  ## a set DOWN at baseline: full reversal looks like Up.
  fry_up <- run_fry_set(sets$up,   "signature_up",   expected_direction = "Down") %>%
    mutate(sig_thresh_used = config$sig_thresh, cor_within = cor_consensus, circularity_r = circ_r)
  fry_down <- run_fry_set(sets$down, "signature_down", expected_direction = "Up") %>%
    mutate(sig_thresh_used = config$sig_thresh, cor_within = cor_consensus, circularity_r = circ_r)

  fry_reversal <- bind_rows(fry_up, fry_down) %>%
    mutate(
      sig_col         = sig_col,
      source_contrast = config$source_contrast,
      test_contrast   = config$test_contrast,
      interpretation = case_when(
        is.na(consistent)               ~ "Set too small to test",
        PValue < 0.05 & consistent       ~ "Reversal supported",
        PValue < 0.05 & !consistent      ~ "Persistent / exacerbated (unexpected direction)",
        TRUE                             ~ "Not significant"
      )
    ) %>%
    relocate(sig_col, source_contrast, test_contrast, set, n, expected, direction, consistent, interpretation)

  ## ---- 6. Driving proteins -- members whose test-contrast t moves in the expected direction ----
  driving_up <- res_test %>%
    filter(uniprot %in% sets$up_ids, t < 0) %>%      # expected Down in test contrast
    transmute(uniprot, gene, set = "signature_up",
              t_source = res_source$t[match(uniprot, res_source$uniprot)],
              t_test = t, logFC_test = logFC, Pi.Val_test = Pi.Val)

  driving_down <- res_test %>%
    filter(uniprot %in% sets$down_ids, t > 0) %>%    # expected Up in test contrast
    transmute(uniprot, gene, set = "signature_down",
              t_source = res_source$t[match(uniprot, res_source$uniprot)],
              t_test = t, logFC_test = logFC, Pi.Val_test = Pi.Val)

  driving_df <- bind_rows(driving_up, driving_down)

  message(sprintf(
    "Driving proteins: %d / %d (up set), %d / %d (down set)",
    nrow(driving_up),   length(sets$up_ids),
    nrow(driving_down), length(sets$down_ids)
  ))

  ## ---- 7. Leading-edge ORA on driving proteins ----
  ## Manual analogue to GSEA leading-edge analysis: which pathways do the
  ## proteins actually moving in the expected direction belong to. Universe
  ## fixed at 1958 proteins per pipeline convention.
  ## >>> VERIFY <<< swap in your existing GO-slim / Reactome TERM2GENE table
  ## rather than rebuilding one here -- this assumes you already have a
  ## `pathway_term2gene` object saved somewhere in the ORA portion of the
  ## pipeline (mirrors `build_pathway_collection()` in the colleague's script).
  ora_leading <- NULL
  if (exists("pathway_term2gene")) {

    all_genes <- res_test$gene[res_test$uniprot %in% rownames(expr_mat)]

    run_ora_leading <- function(gene_vec, label) {
      if (length(gene_vec) < 5) return(tibble())
      tryCatch({
        enricher(
          gene          = gene_vec,
          universe      = all_genes,
          TERM2GENE     = pathway_term2gene,
          pAdjustMethod = "BH",
          pvalueCutoff  = 1,
          qvalueCutoff  = 1
        )@result %>%
          as_tibble() %>%
          filter(p.adjust < 0.1) %>%
          arrange(p.adjust) %>%
          mutate(set = label) %>%
          slice_head(n = 10)
      }, error = function(e) tibble())
    }

    ora_up   <- run_ora_leading(driving_up$gene,   "signature_up_driving")
    ora_down <- run_ora_leading(driving_down$gene, "signature_down_driving")

    ora_leading <- bind_rows(ora_up, ora_down)
  } else {
    message("`pathway_term2gene` not found in environment -- skipping leading-edge ORA. Source your ORA setup script first, or point this at your existing TERM2GENE object.")
  }

  ## ---- Write outputs (suffixed; primary criterion also unsuffixed) ----
  write_both <- function(writer, obj, dir, filename) {
    writer(obj, build_output_path(dir, add_tag(filename, tag)))
    if (sig_col == config$primary_sig_col) writer(obj, build_output_path(dir, filename))
  }
  write_both(write_csv, fry_reversal, config$paths$report_dir, "fry_reversal_signature_plasma.csv")
  write_both(saveRDS,   fry_reversal, config$paths$out_dir,    "fry_reversal_signature_plasma.RDS")
  write_both(write_csv, driving_df,   config$paths$report_dir, "fry_driving_proteins_plasma.csv")
  if (!is.null(ora_leading)) {
    write_both(write_csv, ora_leading, config$paths$report_dir, "fry_leading_edge_ora_plasma.csv")
  }

  print(fry_reversal, width = Inf)

  list(sig_col = sig_col, tag = tag, sets = sets, fry_reversal = fry_reversal,
       driving_df = driving_df, ora_leading = ora_leading)
}

reversal_runs <- imap(config$sig_cols, run_reversal)

fry_comparison <- map_dfr(reversal_runs, "fry_reversal")
write_csv(fry_comparison,
          build_output_path(config$paths$report_dir, "fry_reversal_signature_plasma_comparison.csv"))

## -----------------------------------------------------------------------
## 8. Report figures (for examining -- not manuscript figures)
## -----------------------------------------------------------------------

SET_COLORS <- c(signature_up = colors$red, signature_down = colors$blue)
SET_LABELS <- c(signature_up = "Signature UP", signature_down = "Signature DOWN")
crit_label <- function(sig_col) sprintf("%s < %.2f", sig_col, config$sig_thresh)
CRIT_LEVELS <- crit_label(unname(config$sig_cols))   # facet order = config$sig_cols order

## Running enrichment score along the test-contrast t ranking (same
## definition as fig_04_panel_C_fry.R)
running_es <- function(t_vals, in_set) {
  n <- length(t_vals); n_h <- sum(in_set)
  if (n_h == 0) return(rep(0, n))
  hit_w  <- ifelse(in_set, abs(t_vals), 0)
  miss_w <- 1 / (n - n_h)
  cumsum(ifelse(in_set, hit_w / sum(hit_w), -miss_w))
}

## ---- 8a. Barcode / running-ES plot, one per criterion ----
build_barcode_plot <- function(run) {
  t_rank <- res_test %>%
    filter(!is.na(t), uniprot %in% rownames(expr_mat)) %>%
    arrange(dplyr::desc(t)) %>%
    mutate(rank    = row_number(),
           in_up   = uniprot %in% run$sets$up_ids,
           in_down = uniprot %in% run$sets$down_ids)
  t_rank$es_up   <- running_es(t_rank$t, t_rank$in_up)
  t_rank$es_down <- running_es(t_rank$t, t_rank$in_down)
  n_all <- nrow(t_rank)
  x_sc  <- scale_x_continuous(limits = c(1, n_all), expand = c(0.005, 0))

  set_panels <- function(set_name, in_col, es_col) {
    row   <- run$fry_reversal %>% filter(set == set_name)
    color <- SET_COLORS[[set_name]]
    sub   <- if (is.na(row$PValue)) {
      sprintf("n = %d (too small to test)", row$n)
    } else {
      sprintf("n = %d | fry p = %.3g (mixed %.3g) | direction %s, expected %s",
              row$n, row$PValue, row$PValue.Mixed, row$direction, row$expected)
    }
    p_es <- ggplot(t_rank, aes(x = rank, y = .data[[es_col]])) +
      geom_ribbon(aes(ymin = 0, ymax = .data[[es_col]]), fill = alpha(color, 0.15)) +
      geom_line(colour = color, linewidth = 0.6) +
      geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60", linewidth = 0.3) +
      x_sc +
      labs(title = SET_LABELS[[set_name]], subtitle = sub, x = NULL, y = "Running ES") +
      theme_cr(base_size = 10, title_hjust = 0) +
      theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
            plot.title = element_text(colour = color),
            plot.subtitle = element_text(face = "plain", colour = "grey30", size = 8))
    p_bc <- ggplot(filter(t_rank, .data[[in_col]]),
                   aes(x = rank, xend = rank, y = 0, yend = 1)) +
      geom_segment(colour = color, linewidth = 0.3, alpha = 0.7) +
      x_sc + scale_y_continuous(expand = c(0, 0)) +
      theme_void() +
      theme(panel.background = element_rect(fill = "grey97", colour = NA))
    list(p_es, p_bc)
  }

  p_rank <- ggplot(t_rank, aes(x = rank, y = t)) +
    geom_area(fill = alpha("grey40", 0.2), colour = "grey40", linewidth = 0.3) +
    geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.3) +
    x_sc +
    labs(x = sprintf("Rank (%s t-statistic, n = %d)",
                     config$contrast_labels[[config$test_contrast]], n_all),
         y = "t") +
    theme_cr(base_size = 10)

  wrap_plots(c(set_panels("signature_up", "in_up", "es_up"),
               set_panels("signature_down", "in_down", "es_down"),
               list(p_rank)), ncol = 1) +
    plot_layout(heights = c(2, 0.25, 2, 0.25, 0.7)) +
    plot_annotation(
      title = sprintf("fry reversal: signature defined by %s", crit_label(run$sig_col)),
      subtitle = sprintf("Source: %s | test: %s | within-subject cor = %.3f | circularity r = %.3f",
                         config$contrast_labels[[config$source_contrast]],
                         config$contrast_labels[[config$test_contrast]],
                         cor_consensus, circ_r),
      theme = theme(plot.title = element_text(face = "bold", size = 12),
                    plot.subtitle = element_text(colour = "grey30", size = 9))
    )
}

barcode_plots <- map(reversal_runs, build_barcode_plot)
iwalk(barcode_plots, \(p, tag) {
  out <- build_output_path(config$paths$report_dir, paste0("fry_barcode_plasma_", tag))
  ggsave(paste0(out, ".pdf"), p, width = 8, height = 7, device = cairo_pdf)
  ggsave(paste0(out, ".png"), p, width = 8, height = 7, dpi = 200, bg = "white")
})

## ---- 8b. Comparison figure: set membership + fry results by criterion ----
# (i) source vs test t-statistics, signature members coloured, per criterion
scatter_df <- map_dfr(reversal_runs, \(run) {
  t_join %>%
    mutate(criterion = crit_label(run$sig_col),
           set = case_when(uniprot %in% run$sets$up_ids   ~ "signature_up",
                           uniprot %in% run$sets$down_ids ~ "signature_down",
                           TRUE                           ~ "not in signature"))
}) %>%
  mutate(set       = factor(set, levels = c("not in signature", "signature_up", "signature_down")),
         criterion = factor(criterion, levels = CRIT_LEVELS))

set_counts <- scatter_df %>%
  filter(set != "not in signature") %>%
  dplyr::count(criterion, set) %>%
  group_by(criterion) %>%
  summarise(label = sprintf("UP n = %d\nDOWN n = %d",
                            sum(n[set == "signature_up"]), sum(n[set == "signature_down"])),
            .groups = "drop") %>%
  mutate(criterion = factor(criterion, levels = CRIT_LEVELS))

p_scatter <- ggplot(scatter_df, aes(x = t_source, y = t_test)) +
  geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = "grey70", linewidth = 0.3) +
  geom_point(data = filter(scatter_df, set == "not in signature"),
             colour = "grey80", size = 0.6) +
  geom_point(data = filter(scatter_df, set != "not in signature"),
             aes(colour = set), size = 1.1, alpha = 0.8) +
  geom_text(data = set_counts, aes(x = -Inf, y = Inf, label = label),
            hjust = -0.1, vjust = 1.2, size = 3, fontface = "bold", inherit.aes = FALSE) +
  scale_colour_manual(values = SET_COLORS, labels = SET_LABELS, name = NULL) +
  facet_wrap(~ criterion) +
  labs(x = sprintf("t: %s (source)", config$contrast_labels[[config$source_contrast]]),
       y = sprintf("t: %s (test)",   config$contrast_labels[[config$test_contrast]]),
       title = "Signature membership",
       subtitle = sprintf("Circularity r(t_source, t_test) = %.3f across %d proteins",
                          circ_r, nrow(t_join))) +
  theme_cr(base_size = 10, title_hjust = 0) +
  theme(legend.position = "top",
        plot.subtitle = element_text(face = "plain", colour = "grey30", size = 9))

# (ii) fry p-values per set x criterion
fry_plot_df <- fry_comparison %>%
  mutate(criterion = factor(crit_label(sig_col), levels = CRIT_LEVELS),
         set       = factor(set, levels = names(SET_LABELS)),
         neglogp   = -log10(PValue),
         label     = if_else(is.na(PValue), sprintf("n = %d\nnot tested", n),
                             sprintf("n = %d\np = %.3g\n%s (exp. %s)", n, PValue, direction, expected)))

p_fry <- ggplot(fry_plot_df, aes(x = set, y = neglogp, fill = set)) +
  geom_col(width = 0.6, na.rm = TRUE) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey40") +
  geom_text(aes(y = Inf, label = label),
            vjust = 1.1, size = 2.8, lineheight = 0.9) +
  scale_fill_manual(values = SET_COLORS, guide = "none") +
  scale_x_discrete(labels = SET_LABELS) +
  scale_y_continuous(limits = c(0, max(2, max(fry_plot_df$neglogp, na.rm = TRUE) * 1.8)),
                     expand = expansion(mult = c(0, 0))) +
  facet_wrap(~ criterion) +
  labs(x = NULL, y = "-log10(fry p)", title = "fry result (dashed line = p 0.05)") +
  theme_cr(base_size = 10, title_hjust = 0)

# (iii) barcodes side by side
p_comparison <- (p_scatter / p_fry / wrap_plots(map(barcode_plots, wrap_elements), nrow = 1)) +
  plot_layout(heights = c(1.1, 0.8, 2.2)) +
  plot_annotation(title = "fry reversal: Pi.Val vs P.Value signature definitions",
                  theme = theme(plot.title = element_text(face = "bold", size = 14)))

out <- build_output_path(config$paths$report_dir, "fry_reversal_comparison_plasma")
ggsave(paste0(out, ".pdf"), p_comparison, width = 14, height = 16, device = cairo_pdf)
ggsave(paste0(out, ".png"), p_comparison, width = 14, height = 16, dpi = 150, bg = "white")

## -----------------------------------------------------------------------
## 9. Summary
## -----------------------------------------------------------------------

cat("\n=== fry reversal summary (by significance criterion) ===\n")
print(fry_comparison %>% dplyr::select(sig_col, set, n, expected, direction, PValue, consistent, interpretation),
      width = Inf)
cat(sprintf("\nCircularity r(t_%s, t_%s) = %.3f\n", config$source_contrast, config$test_contrast, circ_r))
cat("\nOutputs (report_dir):\n")
cat(paste0("  ", list.files(config$paths$report_dir, full.names = TRUE), "\n"), sep = "")

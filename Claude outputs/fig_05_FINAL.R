# =============================================================================
# fig_05_FINAL.R
# Figure 5 -- reversal of the cancer signature with training (muscle)
#
#   a  Protein concordance: log2FC CRC vs CTL (x) against log2FC CRC+RET vs CRC
#      (y). Colour = contrast(s) significant at p < 0.05, shade = strictest
#      tier (FDR > Pi > p; Fig 2 scheme). Flanking bars: GO:BP ORA on each
#      quadrant's proteins, placed beside the quadrant they describe
#      (left = x < 0 quadrants, right = x > 0; top = y > 0, bottom = y < 0).
#   b  Pathway concordance: GSEA NES CRC vs CTL against CRC+RET vs CRC for
#      Hallmark and GO Slim pathways at FDR < 0.05 in either contrast
#      (redundancy-filtered representatives, as Figs 2C and 4).
#   c  fry reversal test (06_fry): the cancer signature (proteins with
#      Pi < 0.05 or p < 0.05 in CRC vs CTL, split up/down) tested on the
#      CRC+RET vs CRC contrast; running enrichment score (ES) + barcode per set and criterion.
#
# Replaces fig_05_stitch_FINAL.R + panel scripts (old panel D -- heatmap /
# Sankey -- dropped). Built at print size with the shared publication layer in
# 00_theme.R (journal rules: 178 mm wide, a-c, subtitles to legend notes).
#
# Inputs : 03_differential_abundance/c_data/muscle/limma_results_all_muscle_cv.xlsx
#          XX_analysis/c_data/gsea_consolidated/gsea_pathway_data_consolidated.rds
#          06_fry/c_data/muscle/fry_reversal/fry_reversal_signature_muscle_{pival,pvalue}.RDS
#            (06_fry/a_scripts/muscle/01_fry_analysis_muscle_FINAL.R)
# Outputs: 07_figures/fig_05_reversal/b_figures/fig_05.pdf/.png (+ legend notes)
#          07_figures/fig_05_reversal/c_data/fig_05_data.xlsx
#          07_figures/fig_05_reversal/c_data/fig_05_quadrant_ora.rds
# =============================================================================

setwd(rprojroot::find_rstudio_root_file())
if (!requireNamespace("pacman", quietly = TRUE)) install.packages("pacman")
pacman::p_load(readxl, dplyr, tidyr, tibble, stringr, purrr, ggplot2, ggrepel, ggtext,
               patchwork, cowplot, writexl)

source("07_figures/a_scripts/00_theme.R")                          # colors, FIG_PUB, theme_fig(), fig_with_title(), fig_save()
source("07_figures/fig_06_wgcna/a_scripts/fig_06_term_labels.R")   # go_display_label(): short GO names

# --- 0: Configuration ----------------------------------------------------------
config <- list(
  limma_xlsx   = "03_differential_abundance/c_data/muscle/limma_results_all_muscle_cv.xlsx",
  gsea_data    = "XX_analysis/c_data/gsea_consolidated/gsea_pathway_data_consolidated.rds",
  fry_dir      = "06_fry/c_data/muscle/fry_reversal",
  label_script = "07_figures/fig_05_reversal/a_scripts/fig_05_panel_B_pathway.R",   # pathway_label_map
  go_snapshot  = "00_input/resources/orgHs_GO_BP_snapshot",   # used only if clusterProfiler is missing
  fig_dir      = "07_figures/fig_05_reversal/b_figures",
  data_dir     = "07_figures/fig_05_reversal/c_data",
  gsea_group   = "SURV",
  p_sig        = 0.05,
  fdr          = 0.05
)
dir.create(config$fig_dir,  recursive = TRUE, showWarnings = FALSE)
dir.create(config$data_dir, recursive = TRUE, showWarnings = FALSE)

# Panel a ORA input per quadrant:
#   "all" = every protein in the quadrant (sign of both log2FCs only; as the
#           original 04_pathway_analysis REVERSAL / EXACERBATION ORA)
#   "sig" = only proteins with p < 0.05 in either contrast (the coloured points)
ORA_SET     <- "all"
N_TERMS     <- 5       # terms per quadrant bar chart
JACCARD_MAX <- 0.5     # drop a term sharing > this fraction of genes with a kept one
N_GENE_LAB  <- 3       # gene labels per significance category x direction (panel a)
N_PATH_LAB  <- 4       # pathway labels per quadrant (panel b)

CONTRASTS <- c(Cancer = "CRC vs CTL", Training = "CRC+RET vs CRC")
TIERS     <- c("FDR < 0.05", "\u03a0 < 0.05", "p < 0.05")      # strictest -> least strict
SIG_CATS  <- c("Both", "CRC vs CTL only", "CRC+RET vs CRC only", "Neither")
SIG_PAL   <- setNames(c("#4E8B6F", "#2471A3", "#C0392B", "#9E9E9E"), SIG_CATS)   # as fig_05_style.R pal_shared
SIG_SHADES <- list(   # dark (FDR) -> base (Pi) -> light (p only), Fig 2 scheme
  "Both"                = c(colors$green_dark, colors$green, colors$green_light),
  "CRC vs CTL only"     = c(colors$blue_dark,  colors$blue,  colors$blue_light),
  "CRC+RET vs CRC only" = c(colors$red_dark,   colors$red,   colors$red_light)
)
POINT_PAL <- c(unlist(lapply(names(SIG_SHADES), function(k) setNames(SIG_SHADES[[k]], paste(k, TIERS, sep = "|")))),
               Neither = SIG_PAL[["Neither"]])

# Quadrants: x = CRC vs CTL, y = CRC+RET vs CRC
QUADS <- tribble(
  ~q,   ~title,                  ~kind,          ~side,   ~row,
  "TL", "Reversed (down \u2192 up)",   "Reversed",     "left",  "top",
  "TR", "Exacerbated (up)",            "Exacerbated",  "right", "top",
  "BL", "Exacerbated (down)",          "Exacerbated",  "left",  "bottom",
  "BR", "Reversed (up \u2192 down)",   "Reversed",     "right", "bottom"
)
KIND_COLS <- c(Reversed = colors$blue_dark, Exacerbated = colors$red_dark)

fmt_p <- function(p) ifelse(p < 0.001, "< 0.001", sprintf("= %.3f", p))

# --- 1: Protein data -------------------------------------------------------------
limma <- map(names(CONTRASTS), ~ read_excel(config$limma_xlsx, sheet = .x)) %>% set_names(names(CONTRASTS))

tier_of <- function(fdr, pi, p) case_when(fdr < config$p_sig ~ TIERS[1], pi < config$p_sig ~ TIERS[2],
                                          p < config$p_sig ~ TIERS[3], TRUE ~ NA_character_)
prot <- inner_join(
  limma$Cancer   %>% dplyr::select(uniprot, gene, Ensembl, logFC_CRC = logFC, t_CRC = t, P.Value_CRC = P.Value,
                                   Pi.Val_CRC = Pi.Val, adj.P.Val_CRC = adj.P.Val),
  limma$Training %>% dplyr::select(uniprot, logFC_RET = logFC, t_RET = t, P.Value_RET = P.Value,
                                   Pi.Val_RET = Pi.Val, adj.P.Val_RET = adj.P.Val),
  by = "uniprot") %>%
  mutate(tier_CRC = tier_of(adj.P.Val_CRC, Pi.Val_CRC, P.Value_CRC),
         tier_RET = tier_of(adj.P.Val_RET, Pi.Val_RET, P.Value_RET),
         sig = case_when(!is.na(tier_CRC) & !is.na(tier_RET) ~ "Both",
                         !is.na(tier_CRC) ~ "CRC vs CTL only",
                         !is.na(tier_RET) ~ "CRC+RET vs CRC only",
                         TRUE ~ "Neither"),
         sig = factor(sig, levels = SIG_CATS),
         tier = factor(TIERS[pmin(match(tier_CRC, TIERS), match(tier_RET, TIERS), na.rm = TRUE)], levels = TIERS),
         point_col = if_else(sig == "Neither", "Neither", paste(sig, tier, sep = "|")),
         q = case_when(logFC_CRC < 0 & logFC_RET > 0 ~ "TL", logFC_CRC > 0 & logFC_RET > 0 ~ "TR",
                       logFC_CRC > 0 & logFC_RET < 0 ~ "BR", logFC_CRC < 0 & logFC_RET < 0 ~ "BL")) %>%
  arrange(sig != "Neither", desc(as.integer(tier)))   # significant, strictest, drawn last

quad_n <- prot %>% filter(!is.na(q)) %>% group_by(q) %>%
  summarise(n_total = n(), n_sig = sum(sig != "Neither"), .groups = "drop") %>%
  left_join(QUADS, by = "q")
rho_prot <- suppressWarnings(cor.test(prot$logFC_CRC, prot$logFC_RET, method = "spearman", exact = FALSE))

# --- 2: Quadrant ORA (GO:BP) -----------------------------------------------------
# Same call as 04_pathway_analysis: enrichGO(BP, Ensembl -> Entrez, universe =
# all quantified proteins, BH, minGSSize 10, maxGSSize 500). Without
# clusterProfiler, an identical hypergeometric test on a snapshot of
# org.Hs.eg.db's GO:BP annotation (go_bp_all, as enrichGO uses) -- checked to
# give the same counts and FDRs as enrichGO.
ora_engine <- if (requireNamespace("clusterProfiler", quietly = TRUE) &&
                  requireNamespace("org.Hs.eg.db", quietly = TRUE)) "clusterProfiler" else "snapshot"
universe_ens <- unique(na.omit(prot$Ensembl))

ora_clusterprofiler <- function(query_ens) {
  orgdb <- org.Hs.eg.db::org.Hs.eg.db
  bitr  <- function(x) suppressMessages(suppressWarnings(
    clusterProfiler::bitr(x, fromType = "ENSEMBL", toType = "ENTREZID", OrgDb = orgdb)))
  res <- clusterProfiler::enrichGO(gene = unique(bitr(query_ens)$ENTREZID),
                                   universe = unique(bitr(universe_ens)$ENTREZID),
                                   OrgDb = orgdb, ont = "BP", pAdjustMethod = "BH",
                                   pvalueCutoff = 1, qvalueCutoff = 1,
                                   minGSSize = 10, maxGSSize = 500, readable = TRUE)
  if (is.null(res)) return(tibble())
  as_tibble(res@result) %>% dplyr::select(ID, Description, GeneRatio, BgRatio, pvalue, p.adjust, geneID, Count)
}

ora_snapshot <- function(query_ens) {
  if (!exists(".go_snap", envir = globalenv())) {
    rd <- function(f, nm) setNames(read.delim(gzfile(file.path(config$go_snapshot, f)), header = FALSE,
                                              colClasses = "character"), nm)
    assign(".go_snap", list(go  = rd("go_bp_all.tsv.gz", c("entrez", "go")),
                            ens = rd("ensembl.tsv.gz",   c("entrez", "ensembl")),
                            sym = rd("symbol.tsv.gz",    c("entrez", "symbol"))), envir = globalenv())
  }
  s <- get(".go_snap", envir = globalenv())
  uni <- unique(s$ens$entrez[s$ens$ensembl %in% universe_ens])
  qry <- unique(s$ens$entrez[s$ens$ensembl %in% query_ens])
  ann <- distinct(s$go[s$go$entrez %in% uni, ])
  N   <- n_distinct(ann$entrez)
  qa  <- intersect(qry, ann$entrez)
  n   <- length(qa)
  sym <- setNames(s$sym$symbol, s$sym$entrez)
  ann %>% group_by(ID = go) %>%
    summarise(M = n(), k = sum(entrez %in% qa), genes = paste(sym[intersect(entrez, qa)], collapse = "/"),
              .groups = "drop") %>%
    filter(M >= 10, M <= 500, k > 0) %>%
    mutate(pvalue = phyper(k - 1, M, N - M, n, lower.tail = FALSE),
           p.adjust = p.adjust(pvalue, "BH"),
           Description = unname(suppressMessages(AnnotationDbi::Term(ID))),
           Description = coalesce(Description, ID),
           GeneRatio = paste0(k, "/", n), BgRatio = paste0(M, "/", N)) %>%
    arrange(pvalue) %>%
    transmute(ID, Description, GeneRatio, BgRatio, pvalue, p.adjust, geneID = genes, Count = k)
}

jaccard_top <- function(df, n, max_j) {
  df <- df %>% filter(p.adjust < config$fdr) %>% arrange(p.adjust)
  genes <- strsplit(df$geneID, "/"); keep <- integer(0)
  for (i in seq_len(nrow(df))) {
    if (length(keep) == n) break
    if (all(vapply(keep, function(k) length(intersect(genes[[i]], genes[[k]])) /
                     length(union(genes[[i]], genes[[k]])) <= max_j, logical(1)))) keep <- c(keep, i)
  }
  df[keep, ]
}

ora_input <- prot %>% filter(!is.na(q), !is.na(Ensembl), ORA_SET == "all" | sig != "Neither")
ora_full <- map_dfr(QUADS$q, function(qq) {
  ids <- ora_input$Ensembl[ora_input$q == qq]
  res <- if (ora_engine == "clusterProfiler") ora_clusterprofiler(ids) else ora_snapshot(ids)
  res %>% mutate(q = qq, n_input = length(ids))
}) %>% left_join(QUADS %>% dplyr::select(q, title), by = "q")
saveRDS(list(results = ora_full, engine = ora_engine, set = ORA_SET, date = Sys.Date()),
        file.path(config$data_dir, "fig_05_quadrant_ora.rds"))
message(sprintf("Quadrant ORA (%s, %s): %s", ora_engine, ORA_SET,
                paste(sprintf("%s %d", QUADS$q, map_int(QUADS$q, ~ sum(ora_full$q == .x & ora_full$p.adjust < config$fdr))),
                      collapse = ", ")))

ora_top <- ora_full %>% group_split(q) %>% map_dfr(jaccard_top, n = N_TERMS, max_j = JACCARD_MAX) %>%
  mutate(label = str_trunc(go_display_label(ID, Description), 46),
         neg_log_fdr = -log10(p.adjust))

# --- 3: Pathway data (panel b) ----------------------------------------------------
local({
  exprs  <- parse(config$label_script)
  is_map <- vapply(exprs, function(e) is.call(e) && identical(e[[1]], as.name("<-")) &&
                     identical(e[[2]], as.name("pathway_label_map")), logical(1))
  eval(exprs[[which(is_map)[1]]], envir = globalenv())
})
gsea <- readRDS(config$gsea_data)
rep_lookup <- gsea$representative_lookup %>%
  filter(group == config$gsea_group, tissue == "Muscle", database %in% c("GO Slim", "Hallmark")) %>%
  mutate(database = as.character(database))
nes <- gsea$gsea_supp_full %>%
  filter(group == config$gsea_group, tissue == "Muscle", database %in% c("GO Slim", "Hallmark"),
         comparison %in% names(CONTRASTS)) %>%
  mutate(database = as.character(database)) %>%
  semi_join(rep_lookup, by = c("database", "ID")) %>%
  dplyr::select(database, ID, Description, setSize, comparison, NES, p.adjust) %>%
  pivot_wider(names_from = comparison, values_from = c(NES, p.adjust)) %>%
  filter(p.adjust_Cancer < config$fdr | p.adjust_Training < config$fdr) %>%
  mutate(sig = case_when(p.adjust_Cancer < config$fdr & p.adjust_Training < config$fdr ~ "Both",
                         p.adjust_Cancer < config$fdr ~ "CRC vs CTL only",
                         TRUE ~ "CRC+RET vs CRC only"),
         sig = factor(sig, levels = SIG_CATS),
         label = coalesce(unname(pathway_label_map[Description]),
                          sub("^(.)", "\\U\\1", Description, perl = TRUE)),
         q = case_when(NES_Cancer < 0 & NES_Training > 0 ~ "TL", NES_Cancer > 0 & NES_Training > 0 ~ "TR",
                       NES_Cancer > 0 & NES_Training < 0 ~ "BR", TRUE ~ "BL"))
rho_nes <- suppressWarnings(cor.test(nes$NES_Cancer, nes$NES_Training, method = "spearman", exact = FALSE))
nes_n <- nes %>% count(q, name = "n_total") %>% left_join(QUADS, by = "q")

# --- 4: fry (panel c) --------------------------------------------------------------
FRY_CRIT <- c(pival = "Pi.Val", pvalue = "P.Value")
FRY_LAB  <- c(pival = "\u03a0 < 0.05 signature", pvalue = "p < 0.05 signature")
fry <- map_dfr(names(FRY_CRIT), ~ readRDS(file.path(config$fry_dir, sprintf("fry_reversal_signature_muscle_%s.RDS", .x))) %>%
                 mutate(crit = .x))
running_es <- function(t, in_set) {   # as 06_fry / fig_05_panel_C_fry.R
  n <- length(t); nh <- sum(in_set)
  if (nh == 0) return(rep(0, n))
  cumsum(ifelse(in_set, abs(t) / sum(abs(t[in_set])), -1 / (n - nh)))
}
t_rank <- limma$Training %>% filter(!is.na(t)) %>% arrange(desc(t)) %>% mutate(rank = row_number())
fry_es <- map_dfr(names(FRY_CRIT), function(cr) {
  src <- limma$Cancer %>% filter(.data[[FRY_CRIT[[cr]]]] < config$p_sig)
  sets <- list(signature_up = src$uniprot[src$logFC > 0], signature_down = src$uniprot[src$logFC < 0])
  imap_dfr(sets, function(ids, s) {
    stopifnot(length(ids) == fry$n[fry$crit == cr & fry$set == s])   # same sets as 06_fry
    t_rank %>% transmute(crit = cr, set = s, rank, t, uniprot, in_set = uniprot %in% ids,
                         es = running_es(t, uniprot %in% ids))
  })
})

# --- 5: Panel builders ---------------------------------------------------------------
lim_p <- max(abs(c(prot$logFC_CRC, prot$logFC_RET)), na.rm = TRUE) * 1.04

panel_scatter <- function() {
  lab_df <- prot %>% filter(sig != "Neither") %>%
    mutate(score = pmax(-log10(P.Value_CRC), -log10(P.Value_RET)),
           dir = sign(logFC_CRC)) %>%
    group_by(sig, dir) %>% slice_max(score, n = N_GENE_LAB, with_ties = FALSE) %>% ungroup()
  q_lab <- quad_n %>%
    mutate(x = if_else(side == "left", -lim_p, lim_p) * 0.98, y = if_else(row == "top", lim_p, -lim_p) * 0.98,
           hjust = if_else(side == "left", 0, 1), vjust = if_else(row == "top", 1, 0),
           label = sprintf("%s\n%d of %d sig.", kind, n_sig, n_total))
  tint <- tibble(xmin = c(-Inf, 0, -Inf, 0), xmax = c(0, Inf, 0, Inf), ymin = c(0, 0, -Inf, -Inf),
                 ymax = c(Inf, Inf, 0, 0), kind = c("Reversed", "Exacerbated", "Exacerbated", "Reversed"))
  ggplot(prot, aes(logFC_CRC, logFC_RET)) +
    geom_rect(data = tint, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = kind),
              inherit.aes = FALSE, alpha = 0.07) +
    scale_fill_manual(values = KIND_COLS, guide = "none") +
    geom_hline(yintercept = 0, linewidth = FIG_PUB$line, colour = "grey40", linetype = "dashed") +
    geom_vline(xintercept = 0, linewidth = FIG_PUB$line, colour = "grey40", linetype = "dashed") +
    geom_point(data = filter(prot, sig == "Neither"), aes(colour = point_col), size = 0.5, alpha = 0.5, shape = 16) +
    geom_point(data = filter(prot, sig != "Neither"), aes(colour = point_col), size = 1.0, alpha = 0.9, shape = 16) +
    scale_colour_manual(values = POINT_PAL, guide = "none") +
    geom_text_repel(data = lab_df, aes(label = gene), size = fig_pt(5.5), fontface = "italic",
                    max.overlaps = 30, box.padding = 0.25, point.padding = 0.1, min.segment.length = 0,
                    segment.size = 0.2, segment.colour = "grey50", seed = 26) +
    geom_text(data = q_lab, aes(x, y, label = label, hjust = hjust, vjust = vjust, colour = NULL),
              colour = KIND_COLS[q_lab$kind], size = fig_pt(FIG_PUB$small_size), fontface = "bold",
              lineheight = 0.9) +
    coord_equal(xlim = c(-lim_p, lim_p), ylim = c(-lim_p, lim_p), expand = FALSE) +
    labs(x = expression(log[2]*FC~"CRC vs CTL"), y = expression(log[2]*FC~"CRC+RET vs CRC")) +
    theme_fig()
}

# One quadrant's ORA bars. Left-side quadrants mirror (bars grow away from
# the scatter), so each chart sits beside the quadrant it describes.
panel_ora <- function(qq) {
  meta <- QUADS[QUADS$q == qq, ]
  df <- ora_top %>% filter(q == qq) %>% arrange(p.adjust) %>% mutate(rank = row_number())
  n_in <- sum(ora_input$q == qq)
  ttl <- sprintf("%s  (n = %d)", meta$title, n_in)
  left <- meta$side == "left"
  xmax <- max(c(ora_top$neg_log_fdr, 2), na.rm = TRUE) * 1.05
  base <- ggplot() +
    scale_y_reverse(limits = c(N_TERMS + 0.6, 0.4), expand = c(0, 0)) +
    labs(title = ttl, x = if (meta$row == "bottom") expression(-log[10]~FDR) else NULL, y = NULL) +
    theme_fig() +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.line.y = element_blank(),
          plot.title = element_text(size = FIG_PUB$small_size, face = "bold", colour = KIND_COLS[[meta$kind]],
                                    hjust = if (left) 1 else 0, margin = margin(b = 2)),
          plot.title.position = "panel",
          plot.margin = margin(2, if (left) 2 else 4, 2, if (left) 4 else 2))
  xs <- if (left) scale_x_reverse(limits = c(xmax, 0), expand = c(0, 0), breaks = scales::breaks_pretty(3))
        else      scale_x_continuous(limits = c(0, xmax), expand = c(0, 0), breaks = scales::breaks_pretty(3))
  if (nrow(df) == 0)
    return(base + xs + annotate("text", x = xmax / 2, y = (N_TERMS + 1) / 2, label = "No terms at FDR < 0.05",
                                size = fig_pt(FIG_PUB$small_size), fontface = "italic", colour = "grey45"))
  base +
    geom_col(data = df, aes(x = neg_log_fdr, y = rank), orientation = "y", width = 0.8,
             fill = KIND_COLS[[meta$kind]], alpha = 0.3) +
    geom_vline(xintercept = -log10(config$fdr), linetype = "dotted", linewidth = FIG_PUB$line, colour = "grey30") +
    geom_text(data = df, aes(x = xmax * 0.015, y = rank, label = label), hjust = if (left) 1 else 0,
              size = fig_pt(5.5)) +
    xs
}

panel_nes <- function() {
  lim <- max(abs(c(nes$NES_Cancer, nes$NES_Training))) * 1.22   # headroom for the corner labels
  lab_df <- nes %>% mutate(s = abs(NES_Cancer) + abs(NES_Training)) %>%
    group_by(q) %>% slice_max(s, n = N_PATH_LAB, with_ties = FALSE) %>% ungroup()
  q_lab <- nes_n %>%
    mutate(x = if_else(side == "left", -lim, lim) * 0.98, y = if_else(row == "top", lim, -lim) * 0.98,
           hjust = if_else(side == "left", 0, 1), vjust = if_else(row == "top", 1, 0),
           label = sprintf("%s\nn = %d", kind, n_total))
  tint <- tibble(xmin = c(-Inf, 0, -Inf, 0), xmax = c(0, Inf, 0, Inf), ymin = c(0, 0, -Inf, -Inf),
                 ymax = c(Inf, Inf, 0, 0), kind = c("Reversed", "Exacerbated", "Exacerbated", "Reversed"))
  ggplot(nes, aes(NES_Cancer, NES_Training)) +
    geom_rect(data = tint, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = kind),
              inherit.aes = FALSE, alpha = 0.07) +
    scale_fill_manual(values = KIND_COLS, guide = "none") +
    geom_hline(yintercept = 0, linewidth = FIG_PUB$line, colour = "grey40", linetype = "dashed") +
    geom_vline(xintercept = 0, linewidth = FIG_PUB$line, colour = "grey40", linetype = "dashed") +
    geom_point(aes(colour = sig, shape = database, size = setSize), alpha = 0.85) +
    scale_colour_manual(values = SIG_PAL, guide = "none") +
    scale_shape_manual(values = c(`GO Slim` = 16, Hallmark = 17), name = NULL) +
    scale_size_continuous(range = c(0.8, 3), name = "Set size", breaks = scales::breaks_pretty(3)) +
    geom_text_repel(data = lab_df, aes(label = label), size = fig_pt(5.5), max.overlaps = 30,
                    box.padding = 0.3, min.segment.length = 0, segment.size = 0.2, segment.colour = "grey50",
                    seed = 26) +
    geom_text(data = q_lab, aes(x, y, label = label, hjust = hjust, vjust = vjust),
              colour = KIND_COLS[q_lab$kind], size = fig_pt(FIG_PUB$small_size), fontface = "bold",
              lineheight = 0.9) +
    coord_equal(xlim = c(-lim, lim), ylim = c(-lim, lim), expand = FALSE) +
    labs(x = "NES CRC vs CTL", y = "NES CRC+RET vs CRC") +
    guides(shape = guide_legend(order = 1, override.aes = list(size = 2)), size = guide_legend(order = 2)) +
    theme_fig() +
    theme(legend.position = "bottom", legend.box = "horizontal",
          legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(-4, 0, 0, 0),
          legend.text = element_text(size = FIG_PUB$small_size),
          legend.title = element_text(size = FIG_PUB$small_size, face = "bold"),
          legend.key.size = unit(8, "pt"))
}

SET_COLS <- c(signature_up = colors$red, signature_down = colors$blue)
SET_LABS <- c(signature_up = "Up in CRC", signature_down = "Down in CRC")
es_lim <- range(c(0, fry_es$es)) * 1.1

panel_fry_one <- function(cr) {
  df <- fry_es %>% filter(crit == cr)
  fr <- fry %>% filter(crit == cr) %>% arrange(match(set, names(SET_COLS))) %>%
    mutate(label = sprintf("<span style='color:%s'>%s (n = %d): fry p %s, %s (expected %s)</span>",
                           SET_COLS[set], SET_LABS[set], n, fmt_p(PValue), tolower(direction), tolower(expected)))
  n_all <- max(df$rank)
  p_es <- ggplot(df, aes(rank, es, colour = set)) +
    geom_hline(yintercept = 0, linewidth = FIG_PUB$line, colour = "grey55", linetype = "dashed") +
    geom_line(linewidth = 0.45) +
    scale_colour_manual(values = SET_COLS, guide = "none") +
    scale_x_continuous(limits = c(1, n_all), expand = c(0.005, 0)) +
    scale_y_continuous(limits = es_lim, breaks = scales::breaks_extended(4)) +
    labs(title = FRY_LAB[[cr]], subtitle = paste(fr$label, collapse = "<br>"), x = NULL, y = "ES") +
    theme_fig() +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.line.x = element_blank(),
          plot.title = element_text(size = FIG_PUB$base_size, face = "bold", hjust = 0, margin = margin(b = 1)),
          plot.subtitle = element_markdown(size = 5.5, lineheight = 1.15, hjust = 0, margin = margin(b = 2)),
          plot.title.position = "panel")
  bc <- df %>% filter(in_set) %>% mutate(y = if_else(set == "signature_up", 1, 0))
  p_bc <- ggplot(bc, aes(x = rank, xend = rank, y = y, yend = y + 0.85, colour = set)) +
    geom_segment(linewidth = 0.25) +
    scale_colour_manual(values = SET_COLS, guide = "none") +
    scale_x_continuous(limits = c(1, n_all), expand = c(0.005, 0)) +
    scale_y_continuous(limits = c(-0.05, 1.9), expand = c(0, 0), breaks = c(0.42, 1.42),
                       labels = c("Down", "Up")) +
    labs(x = sprintf("Rank by t, %s", CONTRASTS[["Training"]]), y = NULL) +
    theme_fig() +
    theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(),
          axis.text.y = element_text(size = FIG_PUB$small_size),
          panel.background = element_rect(fill = "grey97", colour = NA))
  p_es / p_bc + plot_layout(heights = c(3, 1))
}
panel_fry <- function() wrap_plots(map(names(FRY_CRIT), panel_fry_one), ncol = 1) &
  theme(plot.margin = margin(2, 4, 2, 10))   # room for the y titles at the column edge

# Shared colour / shade key for a and b
key_plot <- function() {
  df <- tibble(x = 1, y = 1, sig = factor(SIG_CATS[1:3], levels = SIG_CATS[1:3]))
  dt <- tibble(x = 1, y = 1, tier = factor(TIERS, levels = TIERS))
  p <- ggplot() +
    geom_point(data = df, aes(x, y, colour = sig), size = 2) +
    geom_point(data = dt, aes(x, y, fill = tier), shape = 22, colour = NA, size = 2.5) +
    scale_colour_manual(values = SIG_PAL[1:3], name = "Significant in") +
    scale_fill_manual(values = c("grey20", "grey55", "grey85"), name = "Shade (a)") +
    guides(colour = guide_legend(order = 1), fill = guide_legend(order = 2)) +
    theme_void() +
    theme(legend.position = "bottom", legend.box = "horizontal",
          legend.text = element_text(size = FIG_PUB$small_size),
          legend.title = element_text(size = FIG_PUB$small_size, face = "bold"),
          legend.key.size = unit(8, "pt"), legend.spacing.x = unit(3, "pt"))
  cowplot::get_legend(p)
}

# --- 6: Assemble -----------------------------------------------------------------------
W   <- FIG_PUB$width
h_a <- FIG_PUB$strip_h + 3.05
h_key <- 0.22
h_bc <- FIG_PUB$strip_h + 3.15
w_b <- 3.35; w_c <- W - w_b

a_body <- wrap_plots(panel_ora("TL"), panel_ora("BL"), panel_scatter(), panel_ora("TR"), panel_ora("BR"),
                     design = c(area(1, 1), area(2, 1), area(1, 2, 2, 2), area(1, 3), area(2, 3)),
                     widths = c(1.7, 2.75, 1.7))
a <- fig_with_title(a_body, "a", "Protein concordance",
                    sprintf("log2FC in both contrasts (n = %d; Spearman \u03c1 = %.2f); colour = contrast(s) with p < 0.05, shade = strictest tier (FDR, \u03a0, p); bars = GO:BP ORA on each quadrant's %s, FDR < 0.05, top %d non-redundant",
                            nrow(prot), rho_prot$estimate,
                            if (ORA_SET == "all") "proteins" else "p < 0.05 proteins", N_TERMS),
                    W, h_a, left_in = 0.15)
b <- fig_with_title(panel_nes(), "b", "Pathway concordance",
                    sprintf("GSEA NES, Hallmark and GO Slim, FDR < 0.05 in either contrast (n = %d; Spearman \u03c1 = %.2f)",
                            nrow(nes), rho_nes$estimate),
                    w_b, h_bc)
c_ <- fig_with_title(panel_fry(), "c", "Signature reversal (fry)",
                     sprintf("Cancer signature (CRC vs CTL, \u03a0 or p < 0.05) tested on %s; within-subject r = %.2f",
                             CONTRASTS[["Training"]], fry$cor_within[1]),
                     w_c, h_bc)
fig_05 <- plot_grid(a, key_plot(), plot_grid(b, c_, nrow = 1, rel_widths = c(w_b, w_c)),
                    ncol = 1, rel_heights = c(h_a, h_key, h_bc))
fig_h <- h_a + h_key + h_bc
fig_save(fig_05, file.path(config$fig_dir, "fig_05"), W, fig_h)

# --- 7: Companion workbook --------------------------------------------------------------
write_xlsx(list(
  README = tibble(Note = c(
    "Figure 5 (muscle): reversal of the cancer signature with training. Contrasts: CRC vs CTL (Cancer) and CRC+RET vs CRC (Training); blood-adjusted DA (limma, blood_pct covariate).",
    "Panel_a_Proteins: per protein, log2FC / t / p / Pi / FDR in both contrasts; sig = contrast(s) with p < 0.05; tier = strictest threshold passed (point shade); q = quadrant (TL reversed down->up, TR exacerbated up, BL exacerbated down, BR reversed up->down).",
    sprintf("Panel_a_ORA: GO:BP ORA per quadrant (engine: %s; input: %s; universe = all quantified proteins; BH; set size 10-500). shown = plotted (FDR < %.2f, top %d after dropping terms with gene Jaccard > %.1f vs a kept term).",
            ora_engine, if (ORA_SET == "all") "all proteins in the quadrant" else "proteins with p < 0.05 in either contrast",
            config$fdr, N_TERMS, JACCARD_MAX),
    sprintf("Panel_b_Pathways: GSEA (group %s) NES and FDR in both contrasts, Hallmark + GO Slim representatives, FDR < %.2f in either.", config$gsea_group, config$fdr),
    "Panel_c_fry: fry rotation test (06_fry) of the cancer signature (CRC vs CTL Pi < 0.05 or p < 0.05, split by direction) on CRC+RET vs CRC; expected = direction that would mean reversal. Panel_c_ES: running enrichment score and set membership along the CRC+RET vs CRC t ranking.",
    paste("Generated by fig_05_FINAL.R on", Sys.Date()))),
  Panel_a_Proteins = prot %>% mutate(across(where(is.factor), as.character)) %>% dplyr::select(-point_col),
  Panel_a_ORA      = ora_full %>% left_join(ora_top %>% transmute(q, ID, shown = TRUE), by = c("q", "ID")) %>%
                       mutate(shown = coalesce(shown, FALSE)) %>% relocate(q, title, n_input),
  Panel_b_Pathways = nes %>% mutate(across(where(is.factor), as.character)),
  Panel_c_fry      = fry,
  Panel_c_ES       = fry_es
), file.path(config$data_dir, "fig_05_data.xlsx"))

message("Done. Figure 5 written to ", file.path(config$fig_dir, "fig_05.pdf"))

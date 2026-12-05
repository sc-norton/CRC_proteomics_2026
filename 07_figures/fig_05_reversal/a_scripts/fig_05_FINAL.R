# =============================================================================
# fig_05_FINAL.R
# Figure 5 -- reversal of the cancer signature with training
# (muscle = main figure; TISSUE <- "plasma" builds the same figure for plasma)
#
#   a  Protein concordance: log2FC CRC vs CTL (x) against log2FC CRC+RET vs CRC
#      (y), axes through the origin. Colour = contrast(s) with Pi < 0.05,
#      shade = strictest tier (FDR > Pi; Fig 2 scheme). GO:BP ORA bars for each
#      quadrant's proteins sit directly against that quadrant's outer edge
#      (left = x < 0 quadrants, right = x > 0; top = y > 0, bottom = y < 0);
#      the whole panel is one plot in data coordinates so the edges meet.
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
TISSUE <- "muscle"   # "muscle" or "plasma"
stopifnot(TISSUE %in% c("muscle", "plasma"))
TISSUE_LAB <- c(muscle = "Muscle", plasma = "Plasma")[[TISSUE]]
OUT_SFX    <- if (TISSUE == "muscle") "" else paste0("_", TISSUE)   # muscle keeps the fig_05 names

config <- list(
  limma_xlsx   = c(muscle = "03_differential_abundance/c_data/muscle/limma_results_all_muscle_cv.xlsx",   # blood-adjusted
                   plasma = "03_differential_abundance/c_data/plasma/limma_results_all_plasma.xlsx")[[TISSUE]],
  gsea_data    = "XX_analysis/c_data/gsea_consolidated/gsea_pathway_data_consolidated.rds",
  fry_dir      = file.path("06_fry/c_data", TISSUE, "fry_reversal"),   # 06_fry/a_scripts/<tissue>/01_fry_analysis_<tissue>_FINAL.R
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
#   "sig" = only proteins with Pi < 0.05 in either contrast (the coloured points)
ORA_SET     <- "all"
N_TERMS     <- 5       # terms per quadrant bar chart
FILL_NS     <- TRUE    # quadrants with < N_TERMS terms at FDR < 0.05: fill with the next-best
                       # (non-significant) terms, drawn with lighter bars and grey text
JACCARD_MAX <- 0.5     # drop a term sharing > this fraction of genes with a kept one
N_GENE_LAB  <- 3       # gene labels per significance category x direction (panel a)
N_PATH_LAB  <- Inf     # pathway labels per quadrant (panel b); Inf = label every pathway

CONTRASTS <- c(Cancer = "CRC vs CTL", Training = "CRC+RET vs CRC")
TIERS     <- c("FDR < 0.05", "\u03a0 < 0.05")                   # strictest -> least strict (p-only not coloured)
SIG_CATS  <- c("Both", "CRC vs CTL only", "CRC+RET vs CRC only", "Neither")
VIVID <- TRUE   # TRUE = saturated palette (colors$*_vivid in 00_theme.R); FALSE = original muted palette
SIG_PAL <- if (VIVID) setNames(c(colors$green_vivid, colors$blue_vivid, colors$red_vivid, "#9E9E9E"), SIG_CATS) else
                      setNames(c("#4E8B6F", "#2471A3", "#C0392B", "#9E9E9E"), SIG_CATS)   # as fig_05_style.R pal_shared
SIG_SHADES <- if (VIVID) list(   # dark (FDR) -> base (Pi)
  "Both"                = c(colors$green_vivid_dark, colors$green_vivid),
  "CRC vs CTL only"     = c(colors$blue_vivid_dark,  colors$blue_vivid),
  "CRC+RET vs CRC only" = c(colors$red_vivid_dark,   colors$red_vivid)
) else list(                     # Fig 2 scheme
  "Both"                = c(colors$green_dark, colors$green),
  "CRC vs CTL only"     = c(colors$blue_dark,  colors$blue),
  "CRC+RET vs CRC only" = c(colors$red_dark,   colors$red)
)
# fill transparencies (higher = stronger colour)
ALPHA <- if (VIVID) list(tint = 0.10, bar = 0.55, bar_ns = 0.15, point = 1.0) else
                    list(tint = 0.07, bar = 0.30, bar_ns = 0.10, point = 0.9)
POINT_PAL <- c(unlist(lapply(names(SIG_SHADES), function(k) setNames(SIG_SHADES[[k]], paste(k, TIERS, sep = "|")))),
               Neither = "grey80")   # non-significant points (panel a), lighter than SIG_PAL grey

# Quadrants: x = CRC vs CTL, y = CRC+RET vs CRC
QUADS <- tribble(
  ~q,   ~title,                  ~kind,          ~side,   ~row,
  "TL", "Reversed (down \u2192 up)",   "Reversed",     "left",  "top",
  "TR", "Exacerbated (up)",            "Exacerbated",  "right", "top",
  "BL", "Exacerbated (down)",          "Exacerbated",  "left",  "bottom",
  "BR", "Reversed (up \u2192 down)",   "Reversed",     "right", "bottom"
)
KIND_COLS <- if (VIVID) c(Reversed = colors$blue_vivid, Exacerbated = colors$red_vivid) else
                        c(Reversed = colors$blue_dark, Exacerbated = colors$red_dark)

ORA_KEY <- if ("Ensembl" %in% names(readxl::read_excel(config$limma_xlsx, sheet = "Cancer", n_max = 1))) "ENSEMBL" else "UNIPROT"
fmt_p <- function(p) ifelse(p < 0.001, "< 0.001", sprintf("= %.3f", p))

# --- 1: Protein data -------------------------------------------------------------
limma <- map(names(CONTRASTS), ~ read_excel(config$limma_xlsx, sheet = .x)) %>% set_names(names(CONTRASTS))

tier_of <- function(fdr, pi) case_when(fdr < config$p_sig ~ TIERS[1], pi < config$p_sig ~ TIERS[2],
                                       TRUE ~ NA_character_)
prot <- inner_join(
  limma$Cancer   %>% dplyr::select(uniprot, gene, any_of("Ensembl"), logFC_CRC = logFC, t_CRC = t, P.Value_CRC = P.Value,
                                   Pi.Val_CRC = Pi.Val, adj.P.Val_CRC = adj.P.Val),
  limma$Training %>% dplyr::select(uniprot, logFC_RET = logFC, t_RET = t, P.Value_RET = P.Value,
                                   Pi.Val_RET = Pi.Val, adj.P.Val_RET = adj.P.Val),
  by = "uniprot") %>%
  mutate(tier_CRC = tier_of(adj.P.Val_CRC, Pi.Val_CRC),
         tier_RET = tier_of(adj.P.Val_RET, Pi.Val_RET),
         sig = case_when(!is.na(tier_CRC) & !is.na(tier_RET) ~ "Both",
                         !is.na(tier_CRC) ~ "CRC vs CTL only",
                         !is.na(tier_RET) ~ "CRC+RET vs CRC only",
                         TRUE ~ "Neither"),
         sig = factor(sig, levels = SIG_CATS),
         tier = factor(TIERS[pmin(match(tier_CRC, TIERS), match(tier_RET, TIERS), na.rm = TRUE)], levels = TIERS),
         point_col = if_else(sig == "Neither", "Neither", paste(sig, tier, sep = "|")),
         # ORA identifier: Ensembl where the DA table has it (muscle), else UniProt (isoform suffix dropped)
         ora_id = if (ORA_KEY == "ENSEMBL") Ensembl else sub("-\\d+$", "", uniprot),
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
universe_ens <- unique(na.omit(prot$ora_id))

ora_clusterprofiler <- function(query_ens) {
  orgdb <- org.Hs.eg.db::org.Hs.eg.db
  bitr  <- function(x) suppressMessages(suppressWarnings(
    clusterProfiler::bitr(x, fromType = ORA_KEY, toType = "ENTREZID", OrgDb = orgdb)))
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
                            uni = rd("uniprot.tsv.gz",   c("entrez", "ensembl")),   # same column names: id map
                            sym = rd("symbol.tsv.gz",    c("entrez", "symbol"))), envir = globalenv())
  }
  s <- get(".go_snap", envir = globalenv())
  idmap <- if (ORA_KEY == "ENSEMBL") s$ens else s$uni
  uni <- unique(idmap$entrez[idmap$ensembl %in% universe_ens])
  qry <- unique(idmap$entrez[idmap$ensembl %in% query_ens])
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
  # sorted by FDR, so significant terms are always taken first
  df <- df %>% filter(FILL_NS | p.adjust < config$fdr) %>% arrange(p.adjust)
  genes <- strsplit(df$geneID, "/"); keep <- integer(0)
  for (i in seq_len(nrow(df))) {
    if (length(keep) == n) break
    if (all(vapply(keep, function(k) length(intersect(genes[[i]], genes[[k]])) /
                     length(union(genes[[i]], genes[[k]])) <= max_j, logical(1)))) keep <- c(keep, i)
  }
  df[keep, ]
}

ora_input <- prot %>% filter(!is.na(q), !is.na(ora_id), ORA_SET == "all" | sig != "Neither")
ora_full <- map_dfr(QUADS$q, function(qq) {
  ids <- ora_input$ora_id[ora_input$q == qq]
  res <- if (ora_engine == "clusterProfiler") ora_clusterprofiler(ids) else ora_snapshot(ids)
  res %>% mutate(q = qq, n_input = length(ids))
}) %>% left_join(QUADS %>% dplyr::select(q, title), by = "q")
saveRDS(list(results = ora_full, engine = ora_engine, set = ORA_SET, date = Sys.Date()),
        file.path(config$data_dir, paste0("fig_05_quadrant_ora", OUT_SFX, ".rds")))
message(sprintf("Quadrant ORA (%s, %s): %s", ora_engine, ORA_SET,
                paste(sprintf("%s %d", QUADS$q, map_int(QUADS$q, ~ sum(ora_full$q == .x & ora_full$p.adjust < config$fdr))),
                      collapse = ", ")))

ora_top <- ora_full %>% group_split(q) %>% map_dfr(jaccard_top, n = N_TERMS, max_j = JACCARD_MAX) %>%
  mutate(label = str_trunc(go_display_label(ID, Description), 70),
         neg_log_fdr = -log10(p.adjust),
         significant = p.adjust < config$fdr)

# --- 3: Pathway data (panel b) ----------------------------------------------------
local({
  exprs  <- parse(config$label_script)
  is_map <- vapply(exprs, function(e) is.call(e) && identical(e[[1]], as.name("<-")) &&
                     identical(e[[2]], as.name("pathway_label_map")), logical(1))
  eval(exprs[[which(is_map)[1]]], envir = globalenv())
})
gsea <- readRDS(config$gsea_data)
rep_lookup <- gsea$representative_lookup %>%
  filter(group == config$gsea_group, tissue == TISSUE_LAB, database %in% c("GO Slim", "Hallmark")) %>%
  mutate(database = as.character(database))
nes <- gsea$gsea_supp_full %>%
  filter(group == config$gsea_group, tissue == TISSUE_LAB, database %in% c("GO Slim", "Hallmark"),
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
rho_nes <- if (nrow(nes) >= 3) suppressWarnings(cor.test(nes$NES_Cancer, nes$NES_Training, method = "spearman", exact = FALSE)) else list(estimate = NA_real_)
nes_n <- nes %>% count(q, name = "n_total") %>% left_join(QUADS, by = "q")

# --- 4: fry (panel c) --------------------------------------------------------------
FRY_CRIT <- c(pival = "Pi.Val", pvalue = "P.Value")
FRY_LAB  <- c(pival = "\u03a0 < 0.05 signature", pvalue = "p < 0.05 signature")
fry <- map_dfr(names(FRY_CRIT), ~ readRDS(file.path(config$fry_dir, sprintf("fry_reversal_signature_%s_%s.RDS", TISSUE, .x))) %>%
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

# Panel a, one ggplot in data coordinates (coord_fixed): the scatter fills
# [-L, L] x [-L, L] with axes through the origin; each quadrant's ORA bars
# fill the band directly outside it ([-L - F, -L] or [L, L + F], same y
# range as the quadrant), so bars and quadrant share an edge. Bar length is
# -log10 FDR scaled to F; its scale is drawn under the bottom bands.
PA <- list(F_rel = 0.85,    # ORA band width / L
           w_in  = 5.55,    # in -- panel a width (the colour key sits in the rest of the row)
           tick  = 0.025,   # tick length / L
           mid_gap = 0.12,  # gap under y = 0 (fraction of L) for the top bands' axis labels
           axis_col = "grey60")   # interior axes + tick labels

# Pathway names with more than two words go on two lines, split where the
# two lines are most even
wrap_two <- function(x) vapply(x, function(s) {
  w <- strsplit(s, " ")[[1]]
  if (length(w) <= 2) return(s)
  cut <- which.min(vapply(seq_len(length(w) - 1), function(k)
    max(nchar(paste(w[1:k], collapse = " ")), nchar(paste(w[-(1:k)], collapse = " "))), numeric(1)))
  paste(paste(w[1:cut], collapse = " "), paste(w[-(1:cut)], collapse = " "), sep = "\n")
}, character(1), USE.NAMES = FALSE)
panel_a <- function() {
  L <- lim_p; F <- PA$F_rel * L
  tk   <- PA$tick * L
  gap  <- PA$mid_gap * L                     # room under y = 0 for the top bands' axis labels
  slot_top <- L / N_TERMS; slot_bot <- (L - gap) / N_TERMS

  # Each band has its own -log10 FDR scale (own axis): top bands' axis on the
  # scatter's centre line (y = 0, ticks down, labels below), bottom bands'
  # along the bottom edge (ticks down)
  bands <- QUADS %>% dplyr::select(q, kind, side, row) %>%
    left_join(ora_top %>% group_by(q) %>% summarise(top = max(neg_log_fdr), .groups = "drop"), by = "q") %>%
    mutate(vmax = pmax(coalesce(top, 0), -log10(config$fdr) * 1.2) * 1.08,
           sgn = if_else(side == "left", -1, 1),
           ax_y = if_else(row == "top", 0, -L), tdir = -1)
  len <- function(v, qq) v / bands$vmax[match(qq, bands$q)] * F

  # ORA bars: rank 1 at the top of each half
  bars <- ora_top %>% left_join(QUADS %>% dplyr::select(q, kind, side, row), by = "q") %>%
    group_by(q) %>% arrange(p.adjust, .by_group = TRUE) %>% mutate(rank = row_number()) %>% ungroup() %>%
    mutate(sgn  = if_else(side == "left", -1, 1),
           slot = if_else(row == "top", slot_top, slot_bot),
           y_hi = if_else(row == "top", L, -gap) - (rank - 1) * slot,
           ymin = y_hi - slot * 0.92, ymax = y_hi - slot * 0.08, y = (ymin + ymax) / 2,
           x0 = sgn * L, x1 = sgn * (L + len(neg_log_fdr, q)),
           xmin = pmin(x0, x1), xmax = pmax(x0, x1),
           xt = sgn * (L + 0.03 * F), hj = if_else(side == "left", 1, 0),
           label = wrap_two(label))
  empty <- bands %>% filter(!q %in% bars$q) %>%
    mutate(x = sgn * (L + 0.03 * F), hj = if_else(side == "left", 1, 0),
           y = if_else(row == "top", L / 2, -L / 2), label = "No terms at FDR < 0.05")
  fdr_line <- bands %>% mutate(x = sgn * (L + len(-log10(config$fdr), q)),
                               y0 = if_else(row == "top", 0, -L), y1 = if_else(row == "top", L, -gap))
  fdr_ax <- bands %>% mutate(v = map(vmax, function(vm) { b <- scales::breaks_pretty(3)(c(0, vm)); b[b <= vm] })) %>%
    tidyr::unnest(v) %>% mutate(x = sgn * (L + len(v, q)))

  # interior axes: ticks and labels along x = 0 / y = 0
  ab <- scales::breaks_pretty(5)(c(-L, L)); ab <- ab[ab != 0 & abs(ab) < L * 0.97]
  quad_tint <- tibble(xmin = c(-L, 0, -L, 0), xmax = c(0, L, 0, L), ymin = c(0, 0, -L, -L), ymax = c(L, L, 0, 0),
                      kind = c("Reversed", "Exacerbated", "Exacerbated", "Reversed"))
  q_lab <- quad_n %>%
    mutate(x = if_else(side == "left", -L, L) * 0.97, y = if_else(row == "top", L, -L) * 0.97,
           hjust = if_else(side == "left", 0, 1), vjust = if_else(row == "top", 1, 0),
           label = sprintf("%s\n%d of %d sig.", kind, n_sig, n_total))
  lab_df <- prot %>% filter(sig != "Neither") %>%
    mutate(score = pmax(-log10(P.Value_CRC), -log10(P.Value_RET)), dir = sign(logFC_CRC)) %>%
    group_by(sig, dir) %>% slice_max(score, n = N_GENE_LAB, with_ties = FALSE) %>% ungroup()
  txt <- fig_pt(FIG_PUB$small_size); txt_s <- fig_pt(5.5)

  ggplot() +
    # scatter
    geom_rect(data = quad_tint, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = kind), alpha = ALPHA$tint) +
    scale_fill_manual(values = KIND_COLS, guide = "none") +
    annotate("rect", xmin = -L, xmax = L, ymin = -L, ymax = L, fill = NA, colour = "grey75", linewidth = FIG_PUB$line) +
    # interior axes: grey, drawn under the points
    annotate("segment", x = -L, xend = L, y = 0, yend = 0, linewidth = FIG_PUB$line * 1.6, colour = PA$axis_col) +
    annotate("segment", x = 0, xend = 0, y = -L, yend = L, linewidth = FIG_PUB$line * 1.6, colour = PA$axis_col) +
    annotate("segment", x = ab, xend = ab, y = 0, yend = -tk, linewidth = FIG_PUB$line * 1.6, colour = PA$axis_col) +
    annotate("segment", x = 0, xend = -tk, y = ab, yend = ab, linewidth = FIG_PUB$line * 1.6, colour = PA$axis_col) +
    annotate("text", x = ab, y = -tk * 1.6, label = ab, vjust = 1, size = txt, colour = PA$axis_col) +
    annotate("text", x = -tk * 1.6, y = ab, label = ab, hjust = 1, size = txt, colour = PA$axis_col) +
    geom_point(data = filter(prot, sig == "Neither"), aes(logFC_CRC, logFC_RET, colour = point_col),
               size = 0.5, alpha = 0.5, shape = 16) +
    geom_point(data = filter(prot, sig != "Neither"), aes(logFC_CRC, logFC_RET, colour = point_col),
               size = 1.0, alpha = ALPHA$point, shape = 16) +
    scale_colour_manual(values = POINT_PAL, guide = "none") +
    # axis titles just outside the square, centred on their axis (x below, y above)
    annotate("text", x = 0, y = -L - tk * 1.2, vjust = 1, size = txt,
             label = "log[2]*FC~'CRC vs CTL \u2192'", parse = TRUE) +
    annotate("text", x = 0, y = L + tk * 1.2, vjust = 0, size = txt,
             label = "log[2]*FC~'CRC+RET vs CRC \u2191'", parse = TRUE) +
    geom_text_repel(data = lab_df, aes(logFC_CRC, logFC_RET, label = gene), size = txt_s, fontface = "italic",
                    max.overlaps = 30, box.padding = 0.25, point.padding = 0.1, min.segment.length = 0,
                    segment.size = 0.2, segment.colour = "grey50", seed = 26,
                    xlim = c(-L, L), ylim = c(-L, L)) +
    geom_text(data = q_lab, aes(x, y, label = label, hjust = hjust, vjust = vjust),
              colour = KIND_COLS[q_lab$kind], size = txt, fontface = "bold", lineheight = 0.9) +
    # ORA bands
    geom_rect(data = bars, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
              fill = KIND_COLS[bars$kind], alpha = if_else(bars$significant, ALPHA$bar, ALPHA$bar_ns)) +
    geom_segment(data = fdr_line, aes(x = x, xend = x, y = y0, yend = y1), linetype = "dotted",
                 linewidth = FIG_PUB$line, colour = "grey30") +
    geom_text(data = bars, aes(xt, y, label = label, hjust = hj), size = txt_s, lineheight = 0.85,
              colour = if_else(bars$significant, "black", "grey50")) +
    geom_text(data = empty, aes(x, y, label = label, hjust = hj), size = txt_s, fontface = "italic", colour = "grey45") +
    # each band's own -log10 FDR axis (top bands: along the top edge; bottom: along the bottom edge)
    geom_segment(data = bands, aes(x = sgn * L, xend = sgn * (L + F), y = ax_y, yend = ax_y),
                 linewidth = FIG_PUB$line * 1.6, colour = "grey20") +
    geom_segment(data = fdr_ax, aes(x = x, xend = x, y = ax_y, yend = ax_y + tdir * tk),
                 linewidth = FIG_PUB$line * 1.6, colour = "grey20") +
    geom_text(data = fdr_ax, aes(x = x, y = ax_y + tdir * tk * 1.6, label = v, vjust = if_else(tdir > 0, 0, 1)),
              size = txt, colour = "grey20") +
    # axis title under the bottom bands only (the top bands' axis has no room at y = 0)
    geom_text(data = filter(bands, row == "bottom"), aes(x = sgn * (L + F / 2), y = ax_y - tk * 5.6), vjust = 1,
              label = "-log[10]~FDR", parse = TRUE, size = txt) +
    coord_fixed(xlim = c(-L - F, L + F), ylim = c(-L - L * 0.2, L + L * 0.08), expand = FALSE, clip = "off") +
    theme_void() +
    theme(plot.margin = margin(2, 2, 2, 2))
}

panel_nes <- function() {
  lim <- max(abs(c(nes$NES_Cancer, nes$NES_Training))) * 1.22   # headroom for the corner labels
  lab_df <- nes %>% mutate(s = abs(NES_Cancer) + abs(NES_Training)) %>%
    group_by(q) %>% slice_max(s, n = N_PATH_LAB, with_ties = FALSE) %>% ungroup() %>%
    mutate(psize = 1.2 + 2.8 * sqrt(scales::rescale(setSize)))   # ~ drawn point size + margin, so labels clear it
  # Corner labels as obstacles: a grid of unlabelled points over each corner
  # label's box; ggrepel keeps labels off data points, so labels avoid them.
  # Box size from the label text at 6 pt, in data units (panel ~ w_b - 0.45 in).
  du <- 2 * lim / (w_b - 0.45)                                # data units per inch
  box_w <- 0.55 * du; box_h <- 0.24 * du
  obst <- expand_grid(q = QUADS$q, fx = seq(0, 1, length.out = 7), fy = seq(0, 1, length.out = 4)) %>%
    left_join(QUADS %>% dplyr::select(q, side, row), by = "q") %>%
    mutate(sx = if_else(side == "left", -1, 1), sy = if_else(row == "top", 1, -1),
           NES_Cancer = sx * (lim - fx * box_w), NES_Training = sy * (lim - fy * box_h),
           label = "", psize = 2.5)
  rep_df <- bind_rows(lab_df %>% dplyr::select(NES_Cancer, NES_Training, label, psize),
                      obst %>% dplyr::select(NES_Cancer, NES_Training, label, psize))
  q_lab <- nes_n %>%
    mutate(x = if_else(side == "left", -lim, lim) * 0.98, y = if_else(row == "top", lim, -lim) * 0.98,
           hjust = if_else(side == "left", 0, 1), vjust = if_else(row == "top", 1, 0),
           label = sprintf("%s\nn = %d", kind, n_total))
  tint <- tibble(xmin = c(-Inf, 0, -Inf, 0), xmax = c(0, Inf, 0, Inf), ymin = c(0, 0, -Inf, -Inf),
                 ymax = c(Inf, Inf, 0, 0), kind = c("Reversed", "Exacerbated", "Exacerbated", "Reversed"))
  ggplot(nes, aes(NES_Cancer, NES_Training)) +
    geom_rect(data = tint, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = kind),
              inherit.aes = FALSE, alpha = ALPHA$tint) +
    scale_fill_manual(values = KIND_COLS, guide = "none") +
    geom_hline(yintercept = 0, linewidth = FIG_PUB$line, colour = "grey40", linetype = "dashed") +
    geom_vline(xintercept = 0, linewidth = FIG_PUB$line, colour = "grey40", linetype = "dashed") +
    geom_point(aes(colour = sig, shape = database, size = setSize), alpha = 0.85) +
    scale_colour_manual(values = SIG_PAL, guide = "none") +
    scale_shape_manual(values = c(`GO Slim` = 16, Hallmark = 17), name = NULL) +
    scale_size_continuous(range = c(0.8, 3), name = "Set size", breaks = scales::breaks_pretty(3)) +
    geom_text_repel(data = rep_df, aes(label = label, point.size = psize), size = fig_pt(5.5),
                    max.overlaps = Inf, box.padding = 0.15, point.padding = 0.05, force = 2, force_pull = 0.5,
                    max.iter = 20000, max.time = 3, min.segment.length = 0, segment.size = 0.2,
                    segment.colour = "grey50", xlim = c(-lim, lim), ylim = c(-lim, lim), seed = 26) +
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

SET_COLS <- c(signature_up = SIG_PAL[["CRC+RET vs CRC only"]], signature_down = SIG_PAL[["CRC vs CTL only"]])
SET_LABS <- c(signature_up = "Up in CRC", signature_down = "Down in CRC")
es_lim <- range(c(0, fry_es$es)) * 1.1

panel_fry_one <- function(cr) {
  df <- fry_es %>% filter(crit == cr)
  fr <- fry %>% filter(crit == cr) %>% arrange(match(set, names(SET_COLS))) %>%
    mutate(label = if_else(is.na(PValue),
                           sprintf("<span style='color:%s'>%s (n = %d): not tested (too few proteins)</span>",
                                   SET_COLS[set], SET_LABS[set], n),
                           sprintf("<span style='color:%s'>%s (n = %d): fry p %s, %s (expected %s)</span>",
                                   SET_COLS[set], SET_LABS[set], n, fmt_p(PValue), tolower(direction), tolower(expected))))
  n_all <- max(df$rank)
  p_es <- ggplot(df %>% group_by(set) %>% filter(any(in_set)) %>% ungroup(),   # no line for an empty set
                 aes(rank, es, colour = set)) +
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
    scale_fill_manual(values = c("grey20", "grey60"), name = "Shade") +
    guides(colour = guide_legend(order = 1), fill = guide_legend(order = 2)) +
    theme_void() +
    theme(legend.position = "right", legend.box = "vertical", legend.box.just = "left",
          legend.text = element_text(size = FIG_PUB$small_size),
          legend.title = element_text(size = FIG_PUB$small_size, face = "bold"),
          legend.key.size = unit(8, "pt"), legend.spacing.y = unit(6, "pt"))
  cowplot::get_legend(p)
}

# --- 6: Assemble -----------------------------------------------------------------------
W   <- FIG_PUB$width
# panel a height follows its fixed aspect: width PA$w_in covers 2L + 2F, height 2.28L
h_a <- FIG_PUB$strip_h + PA$w_in * 2.28 / (2 + 2 * PA$F_rel) + 0.04
h_bc <- FIG_PUB$strip_h + 3.15
w_b <- 3.35; w_c <- W - w_b

a_body <- plot_grid(panel_a(), plot_grid(NULL, key_plot(), NULL, ncol = 1, rel_heights = c(1, 1.2, 1)),
                    nrow = 1, rel_widths = c(PA$w_in, W - PA$w_in))
a <- fig_with_title(a_body, "a", "Protein concordance",
                    sprintf("%s; log2FC in both contrasts (n = %d; Spearman \u03c1 = %.2f); colour = contrast(s) with \u03a0 < 0.05, shade = strictest tier (FDR, \u03a0); bars = GO:BP ORA on each quadrant's %s, FDR < 0.05, top %d non-redundant",
                            TISSUE_LAB, nrow(prot), rho_prot$estimate,
                            if (ORA_SET == "all") "proteins" else "\u03a0 < 0.05 proteins", N_TERMS),
                    W, h_a, left_in = 0.15)
b <- fig_with_title(panel_nes(), "b", "Pathway concordance",
                    sprintf("GSEA NES, Hallmark and GO Slim, FDR < 0.05 in either contrast (n = %d; Spearman \u03c1 = %.2f)",
                            nrow(nes), rho_nes$estimate),
                    w_b, h_bc)
c_ <- fig_with_title(panel_fry(), "c", "Signature reversal (fry)",
                     sprintf("Cancer signature (CRC vs CTL, \u03a0 or p < 0.05) tested on %s; within-subject r = %.2f",
                             CONTRASTS[["Training"]], fry$cor_within[1]),
                     w_c, h_bc)
fig_05 <- plot_grid(a, plot_grid(b, c_, nrow = 1, rel_widths = c(w_b, w_c)),
                    ncol = 1, rel_heights = c(h_a, h_bc))
fig_h <- h_a + h_bc
fig_save(fig_05, file.path(config$fig_dir, paste0("fig_05", OUT_SFX)), W, fig_h)

# --- 7: Companion workbook --------------------------------------------------------------
write_xlsx(list(
  README = tibble(Note = c(
    sprintf("Figure 5 (%s): reversal of the cancer signature with training. Contrasts: CRC vs CTL (Cancer) and CRC+RET vs CRC (Training); %s.",
            TISSUE, if (TISSUE == "muscle") "blood-adjusted DA (limma, blood_pct covariate)" else "DA without covariates (as 03_differential_abundance plasma)"),
    "Panel_a_Proteins: per protein, log2FC / t / p / Pi / FDR in both contrasts; sig = contrast(s) with Pi < 0.05; tier = strictest threshold passed (FDR or Pi; point shade); q = quadrant (TL reversed down->up, TR exacerbated up, BL exacerbated down, BR reversed up->down).",
    sprintf("Panel_a_ORA: GO:BP ORA per quadrant (engine: %s; input: %s; universe = all quantified proteins; BH; set size 10-500). shown = plotted (top %d by FDR after dropping terms with gene Jaccard > %.1f vs a kept term; terms at FDR >= %.2f, if any, are drawn with lighter bars to fill a quadrant).",
            ora_engine, if (ORA_SET == "all") "all proteins in the quadrant" else "proteins with Pi < 0.05 in either contrast",
            N_TERMS, JACCARD_MAX, config$fdr),
    sprintf("Panel_b_Pathways: GSEA (group %s) NES and FDR in both contrasts, Hallmark + GO Slim representatives, FDR < %.2f in either.", config$gsea_group, config$fdr),
    "Panel_c_fry: fry rotation test (06_fry) of the cancer signature (CRC vs CTL Pi < 0.05 or p < 0.05, split by direction) on CRC+RET vs CRC; expected = direction that would mean reversal. Panel_c_ES: running enrichment score and set membership along the CRC+RET vs CRC t ranking.",
    paste("Generated by fig_05_FINAL.R on", Sys.Date()))),
  Panel_a_Proteins = prot %>% mutate(across(where(is.factor), as.character)) %>% dplyr::select(-point_col),
  Panel_a_ORA      = ora_full %>% left_join(ora_top %>% transmute(q, ID, shown = TRUE), by = c("q", "ID")) %>%
                       mutate(shown = coalesce(shown, FALSE)) %>% relocate(q, title, n_input),
  Panel_b_Pathways = nes %>% mutate(across(where(is.factor), as.character)),
  Panel_c_fry      = fry,
  Panel_c_ES       = fry_es
), file.path(config$data_dir, paste0("fig_05_data", OUT_SFX, ".xlsx")))

message("Done. Figure 5 written to ", file.path(config$fig_dir, paste0("fig_05", OUT_SFX, ".pdf")))

# =============================================================================
# fig_99_N_leading_edge_overlap.R
# TAMM / OMRF 2026 conference slides -- for the pathways blood-robust and UP in
# both CRC vs CTL and CRC+RET vs CRC (fig_99_L), are the SAME proteins driving
# the baseline difference and the training increase?
#
# GSEA leading edge (core_enrichment) = the proteins that drive a pathway's
# enrichment score. For each pathway we compare the leading edge in CRC vs CTL
# with the leading edge in CRC+RET vs CRC.
#
# Figures
#   fig_99_N_leading_edge_venn_grid   -- one 2-circle Venn per pathway
#       (light green = CRC vs CTL only, dark green = training only, middle =
#       shared); under each: Jaccard index and hypergeometric overlap p
#       (universe = the pathway's measured members, setSize)
#   fig_99_N_leading_edge_pooled      -- one Venn of the union of leading-edge
#       proteins across all pathways + the protein classes in each region
#       (fibrillar vs basement-membrane collagen, adhesion, actin, ...),
#       i.e. "same pathways, different proteins?"
#   fig_99_N_leading_edge_member_scatter -- every measured member of each
#       pathway: limma t in CRC vs CTL (x) vs CRC+RET vs CRC (y), coloured by
#       leading-edge status. Dashed lines = each contrast's leading-edge
#       cut-off (lowest t inside the leading edge). Shows whether proteins in
#       only one leading edge are truly discordant or just fell on the other
#       side of the cut-off in the other contrast.
#   fig_99_N_leading_edge_concordance -- for proteins in only ONE leading
#       edge, where they sit in the OTHER contrast (t aligned to that
#       contrast's NES): same direction but below its leading-edge cut-off
#       (0 < t < cut-off: "missed the cut"), weakly opposite (-1 <= t <= 0),
#       or clearly opposite (t < -1: truly discordant), per pathway.
#
# Pathway members are rebuilt from the same sources the robust GSEA used:
# msigdbr (Hallmark, Reactome; needs the msigdbr package) and org.Hs.eg.db
# GOALL (GO, incl. child terms, as gseGO), intersected with the ranked
# proteins. Each rebuilt size is checked against GSEA's setSize.
#
# Same selection as fig_99_L: concordance call "robust" in both contrasts
# (FDR < 0.05, same NES sign, unadjusted AND blood_pct ranking) after the
# representative_lookup redundancy filter. Leading edges from the ranking in
# config$ranking (blood_pct = the original GSEA).
# Outputs: fig_99_N_*.pdf/.png + fig_99_N_leading_edge_overlap.xlsx
# =============================================================================

# --- 0: Setup ----------------------------------------------------------------
# dplyr::select/count/desc/first are namespaced on purpose: Bioconductor
# packages loaded in the same session (S4Vectors, IRanges, AnnotationDbi) mask them.
setwd(rprojroot::find_rstudio_root_file())
if (!requireNamespace("pacman", quietly = TRUE)) install.packages("pacman")
pacman::p_load(dplyr, tidyr, tibble, stringr, purrr, ggplot2, ggforce, patchwork, scales, openxlsx)

# --- Configuration -----------------------------------------------------------
config <- list(
  robust_rds   = "99_sensitivity_analysis/c_data/blood_robust_contrasts/blood_robust_contrasts_muscle.rds",
  gsea_data    = "03_analysis/c_data/gsea_consolidated/gsea_pathway_data_consolidated.rds",
  theme_file   = "07_figures/a_scripts/00_theme.R",
  label_script = "07_figures/fig_05_reversal/a_scripts/fig_05_panel_B_pathway.R",
  fig_dir      = "07_figures/fig_99_TAMM_OMRF_2026/b_figures",
  data_dir     = "07_figures/fig_99_TAMM_OMRF_2026/c_data",
  out_stem     = "fig_99_N_leading_edge",
  gsea_group   = "SURV",
  tissue       = "Muscle",
  databases    = c("Hallmark", "GO:BP", "GO:CC", "GO:MF", "KEGG", "Reactome"),
  use_redundancy_filter = TRUE,
  ranking      = "blood_pct",       # leading edges from this GSEA ranking ("blood_pct" or "none")
  contrasts    = c(Cancer = "CRC vs CTL", Training = "CRC+RET vs CRC"),
  wrap_width   = 22,
  grid_ncol    = 5,
  grid_fig_w   = 7.5,
  grid_row_h   = 1.75,
  pooled_fig_w = 7.5,
  pooled_fig_h = 2.9,
  base_size    = 9,
  count_size   = 3.4,
  scatter_ncol = 5,
  scatter_fig_w = 7.5,
  scatter_row_h = 1.9,
  opposite_t   = 1,                # t < -opposite_t in the other contrast = clearly opposite
  concord_fig_w = 7,
  # protein classes: rule-based grouping by gene symbol, FIRST matching pattern
  # wins. colour = theme colour name. Edit freely; check "Other" in the xlsx.
  classes = tribble(
    ~class,                      ~colour,        ~pattern,
    "Fibrillar collagen",        "red_dark",     "^COL(1|2|3|5|11|24|27)A",
    "Basement membrane / ECM",   "red",          "^(COL4A|COL6A|COL15A|COL18A|LAM[ABC]|NID[12]$|HSPG2$|FN1$|FBN|FBLN|TNC$|TNX|POSTN$|SPARC|THBS|LUM$|DCN$|BGN$|ASPN$|PRELP$|FMOD$|OGN$|MFAP|EMILIN|ELN$|LTBP|VCAN$|MGP$|COMP$|CILP|EFEMP|MATN|VTN$|TGFBI$|SMOC|NPNT$|AEBP1$|CLEC3B$|SERPINF1$|MMP|TIMP|LOX|PLOD|P4H|SERPINH1$|ADAMTS|PCOLCE|TGM2$)",
    "Vascular / stromal",        "orange",       "^(PECAM1|CDH13|AOC3|MME$|BCAM|THY1$|VIM$|AQP1$|CD81$|LGALS1$|S100A4$|AGT$|B2M$|GYPC$|TPSB2$|CTSG$|LCP1$|SERPINA3$)",
    "Sarcomere / Z-disc",        "purple",       "^(TTN$|NEB$|MYOT$|MYOZ|TCAP$|MYPN$|TNN[CIT]|TMOD|MYBP|MYH[1-8]$|MYL[1-3]$|MYLPF|MYOM|OBSCN$|LDB3$|KLHL41$|XIRP|SYNPO|CASQ|DES$|FHL|CAPN3$|CAPZ|ACTN[23]$|CSRP3$|ANKRD)",
    "Costamere / adhesion",      "purple_light", "^(ITG|TLN|VCL$|PXN$|FLN[ABC]$|ZYX$|PTK2|ACTN[14]$|CSRP[12]$|PDLIM|LIMS|PARV|ILK$|TNS[1-4]$|SORBS|VASP$|LPP$|FERMT|CAV[1-3]$|DAG1$|SGC|SNT[AB]|SSPN$|DMD$|UTRN$|PLEC$|JUP$|CD9$|CD151$|EMD$)",
    "Actin cytoskeleton",        "blue",         "^(ACT[ABG]|ACTR|ARPC|MYH(9|10|11|14)$|MYL(6|9|12)|MYLK|TPM|CFL|PFN|WAS|DIAPH|CAP[12]$|TMSB|GSN$|CNN|TAGLN|DSTN$|CORO|ARHGEF|ARHGAP|RHO[ABCG]$|ROCK|MYO1|MYO6|SPTA|SPTB|ADD[1-3]$|EPB41|AHNAK|MSN$|EZR$|RDX$|IQGAP|FSCN|LASP|PLS3|CALD1|DBNL|CTTN|PALLD|MARCKS|COBL|GMF|CRIP|SEPTIN|AKAP12|CDC42)",
    "Microtubule / trafficking", "blue_light",   "^(TUB|MAPRE|TBCB|DYN|DCTN|KIF|EHD|RAB|ARF[16]$|SNX|CLTC|DNM|CHMP|COPA|PICALM|VAPB|YKT6|MYOF|DYSF|PACSIN|KTN1$|APPL|SDCBP)",
    "Ribosome / translation",    "green",        "^(RPL|RPS|EEF|EIF|PABPC|NPM1$|SERBP1$|BZW|G3BP|HNRNP|DDX3X$|PUF60$|RARS|RAN$|OLA1$)",
    "ER / chaperone / folding",  "green_light",  "^(HSPA|HSP90|HSPB|DNAJ|CALR$|CANX$|HYOU1$|PDIA|PPIA$|PPIB$|CALU$|RCN|AHSA|BAG3|LRRC59|PDCL3|STOML2|NOL3)",
    "Ca2+-binding / S100",       "yellow",       "^(S100|ANXA|CPNE|SRI$|HPCAL|HRC$|PLCD|CLIC|SNCA)",
    "Signalling",                "aqua_dark",    "^(MAPK|MAP2K|YWHA|PTPN|PAK|CRK$|RRAS|ARRB|PPP1|PPP3|STAT|RIC8|CTBP|MAP3K)",
    "Metabolic enzyme",          "brown",        "^(ALDO|ENO[1-3]$|PKM$|LDH|TKT$|ADSS|ATIC$|GLOD|SLC25|PDXP|NDUF|CAT$|SLC2A|PLIN|LYPLA|PHPT1|PHYKPL|MSRB|GLRX|DNAJA3|PADI)"
  )
)
dir.create(config$fig_dir,  showWarnings = FALSE, recursive = TRUE)
dir.create(config$data_dir, showWarnings = FALSE, recursive = TRUE)

source(config$theme_file)

local({   # pathway_label_map only (short Hallmark names), as fig_99_H / L
  exprs  <- parse(config$label_script)
  is_map <- vapply(exprs, \(e) is.call(e) && identical(e[[1]], as.name("<-")) &&
                     identical(e[[2]], as.name("pathway_label_map")), logical(1))
  if (!any(is_map)) stop("pathway_label_map not found in ", config$label_script)
  eval(exprs[[which(is_map)[1]]], envir = globalenv())
})

SHORT_LABELS <- c(
  "Regulation of Insulin-like Growth Factor (IGF) transport and uptake by Insulin-like Growth Factor Binding Proteins (IGFBPs)" = "IGF transport & uptake by IGFBPs",
  "Platelet activation, signaling and aggregation" = "Platelet activation"
)
fix_label <- function(desc, db) {
  short <- if_else(db == "Hallmark", unname(pathway_label_map[desc]), NA_character_)
  x <- coalesce(short, unname(SHORT_LABELS[desc]), desc)
  paste0(toupper(substr(x, 1, 1)), substring(x, 2))
}

REGION_COLS <- c(Cancer = colors$green_light, Training = colors$green_dark)
REGION_LEVELS <- c("CRC vs CTL only", "Shared", "Training only")

# --- 1: Load + select pathways (as fig_99_L) ---------------------------------
if (!file.exists(config$robust_rds)) {
  stop("Robust GSEA results not found at ", config$robust_rds,
       " -- run 99_sensitivity_analysis/a_scripts/02_blood_robust_contrasts_muscle.R first.")
}
rob     <- readRDS(config$robust_rds)
concord <- rob$concordance
gsea    <- rob$gsea_long
if (is.null(gsea) || !"core_enrichment" %in% names(gsea)) stop("gsea_long with core_enrichment not in ", config$robust_rds)

both <- concord |>
  filter(contrast %in% names(config$contrasts), database %in% config$databases) |>
  dplyr::select(contrast, database, ID, Description, pathway_call) |>
  pivot_wider(names_from = contrast, values_from = pathway_call, names_prefix = "call_") |>
  filter(call_Cancer == "robust", call_Training == "robust")

if (config$use_redundancy_filter) {
  rep_lookup <- readRDS(config$gsea_data)$representative_lookup |>
    filter(group == config$gsea_group, tissue == config$tissue) |>
    transmute(database = as.character(database), ID) |>
    distinct()
  both <- both |> semi_join(rep_lookup, by = c("database", "ID"))
}
if (nrow(both) == 0) stop("No pathways robust in both contrasts.")
message(sprintf("%d pathways robust in both contrasts", nrow(both)))

# --- 2: Leading edges -> gene symbols ----------------------------------------
# core_enrichment holds Ensembl IDs (GO/Reactome/Hallmark) or Entrez (KEGG)
id_map <- rob$protein_table |>
  distinct(Ensembl, gene) |>
  filter(!is.na(Ensembl), !is.na(gene)) |>
  separate_rows(Ensembl, sep = "[;|,]\\s*") |>
  distinct(Ensembl, .keep_all = TRUE)
entrez_map <- NULL
to_symbol <- function(ids) {
  sym <- id_map$gene[match(ids, id_map$Ensembl)]
  if (any(is.na(sym) & str_detect(ids, "^[0-9]+$"))) {
    if (is.null(entrez_map) && requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
      entrez_map <<- suppressMessages(AnnotationDbi::select(org.Hs.eg.db::org.Hs.eg.db, keys = unique(ids[str_detect(ids, "^[0-9]+$")]),
                                                            keytype = "ENTREZID", columns = "SYMBOL"))
    }
    if (!is.null(entrez_map)) sym <- coalesce(sym, entrez_map$SYMBOL[match(ids, entrez_map$ENTREZID)])
  }
  coalesce(sym, ids)
}

le <- gsea |>
  filter(ranking == config$ranking, contrast %in% names(config$contrasts)) |>
  semi_join(both, by = c("database", "ID")) |>
  transmute(contrast, database, ID, setSize, genes = str_split(core_enrichment, "/")) |>
  dplyr::mutate(genes = map(genes, \(g) unique(to_symbol(g))))
if (n_distinct(paste(le$database, le$ID, le$contrast)) != 2 * nrow(both)) {
  warning("Some pathways are missing a leading edge for one contrast in ranking '", config$ranking, "'.")
}

classify <- function(g) {
  out <- rep("Other", length(g))
  for (i in rev(seq_len(nrow(config$classes)))) out[str_detect(g, config$classes$pattern[i])] <- config$classes$class[i]
  out
}

# --- 3: Per-pathway overlap --------------------------------------------------
per_path <- le |>
  dplyr::select(-setSize) |>
  pivot_wider(names_from = contrast, values_from = genes) |>
  left_join(le |> distinct(database, ID, setSize), by = c("database", "ID")) |>
  left_join(both |> dplyr::select(database, ID, Description), by = c("database", "ID")) |>
  dplyr::mutate(
    shared       = map2(Cancer, Training, intersect),
    cancer_only  = map2(Cancer, Training, setdiff),
    train_only   = map2(Training, Cancer, setdiff),
    n_cancer     = lengths(Cancer), n_train = lengths(Training),
    n_shared     = lengths(shared), n_cancer_only = lengths(cancer_only), n_train_only = lengths(train_only),
    n_neither    = pmax(setSize - n_shared - n_cancer_only - n_train_only, 0L),
    jaccard      = n_shared / (n_shared + n_cancer_only + n_train_only),
    # P(overlap >= observed) if the two leading edges were drawn independently from the pathway
    p_overlap    = stats::phyper(n_shared - 1, n_cancer, setSize - n_cancer, n_train, lower.tail = FALSE),
    name         = fix_label(Description, database),
    title        = paste0(str_wrap(name, config$wrap_width), "\n(", database, ")")
  ) |>
  arrange(dplyr::desc(jaccard))

# --- 4: Venn builder ---------------------------------------------------------
circ <- tibble(x0 = c(-0.55, 0.55), y0 = 0, r = 1, set = names(config$contrasts))
venn_counts <- function(df) {
  df |> transmute(title, x = list(c(-1.0, 0, 1.0)), y = list(c(0, 0, 0)),
                  lab = pmap(list(n_cancer_only, n_shared, n_train_only), \(a, b, c) c(a, b, c)),
                  colr = list(c("black", "white", "white"))) |>
    unnest(c(x, y, lab, colr))
}

venn_grid <- function(df) {
  df <- df |> dplyr::mutate(title = factor(title, levels = df$title))
  lab <- venn_counts(df) |> dplyr::mutate(title = factor(title, levels = levels(df$title)))
  stats_lab <- df |> transmute(title, lab = sprintf("J = %.2f | p %s", jaccard,
                                                    if_else(p_overlap < 0.001, "< 0.001", sprintf("= %.3f", p_overlap))))
  ggplot() +
    geom_circle(data = tidyr::crossing(circ, title = df$title),
                aes(x0 = x0, y0 = y0, r = r, fill = set), alpha = 0.75, colour = "grey25") +
    geom_text(data = lab, aes(x, y, label = lab, colour = I(colr)), size = config$count_size, fontface = "bold") +
    geom_text(data = stats_lab, aes(0, -1.32, label = lab), size = 2.4, colour = "grey25") +
    scale_fill_manual(values = REGION_COLS, labels = config$contrasts, name = "Leading edge in:") +
    coord_fixed(xlim = c(-1.6, 1.6), ylim = c(-1.5, 1.05), clip = "off") +
    facet_wrap(~ title, ncol = config$grid_ncol) +
    theme_void(base_size = config$base_size) +
    theme(strip.text = element_text(size = config$base_size - 1.5, face = "bold", lineheight = 0.9,
                                    margin = margin(b = 2)),
          legend.position = "bottom",
          legend.title = element_text(size = config$base_size - 1, face = "bold"),
          legend.text  = element_text(size = config$base_size - 1, face = "bold"),
          panel.spacing = unit(6, "pt"),
          plot.caption = element_text(size = config$base_size - 2, colour = "grey30", hjust = 0),
          plot.caption.position = "plot",
          plot.margin = margin(4, 4, 4, 4)) +
    labs(caption = "Counts = leading-edge proteins. J = Jaccard index (shared / union). p = hypergeometric overlap within the pathway's measured proteins.")
}

p_grid <- venn_grid(per_path)
n_rows <- ceiling(nrow(per_path) / config$grid_ncol)
out <- file.path(config$fig_dir, paste0(config$out_stem, "_venn_grid"))
ggsave(paste0(out, ".pdf"), p_grid, width = config$grid_fig_w, height = 0.7 + config$grid_row_h * n_rows, device = cairo_pdf)
ggsave(paste0(out, ".png"), p_grid, width = config$grid_fig_w, height = 0.7 + config$grid_row_h * n_rows, dpi = 300, bg = "white")

# --- 5: Pooled overlap + protein classes --------------------------------------
pool_c <- unique(unlist(per_path$Cancer)); pool_t <- unique(unlist(per_path$Training))
pooled <- tibble(gene = union(pool_c, pool_t)) |>
  dplyr::mutate(in_cancer = gene %in% pool_c, in_train = gene %in% pool_t,
                region = factor(case_when(in_cancer & in_train ~ "Shared",
                                          in_cancer ~ "CRC vs CTL only",
                                          TRUE ~ "Training only"), levels = REGION_LEVELS),
                class = classify(gene),
                n_pathways = map_int(gene, \(g) sum(map_lgl(seq_len(nrow(per_path)), \(i)
                  g %in% c(per_path$Cancer[[i]], per_path$Training[[i]])))))
pool_n <- pooled |> dplyr::count(region, .drop = FALSE)
pool_lab <- tibble(x = c(-1.0, 0, 1.0), y = 0, lab = pool_n$n[match(REGION_LEVELS, pool_n$region)],
                   colr = c("black", "white", "white"))
pool_j <- sum(pooled$region == "Shared") / nrow(pooled)

p_pool_venn <- ggplot() +
  geom_circle(data = circ, aes(x0 = x0, y0 = y0, r = r, fill = set), alpha = 0.75, colour = "grey25") +
  geom_text(data = pool_lab, aes(x, y, label = lab, colour = I(colr)), size = config$count_size + 0.6, fontface = "bold") +
  annotate("text", x = c(-0.95, 0.95), y = 1.08, label = str_replace(config$contrasts, " vs ", "\nvs "),
           size = 2.8, fontface = "bold", lineheight = 0.9, vjust = 0, colour = c(colors$green, colors$green_dark)) +
  annotate("text", x = 0, y = -1.12, label = sprintf("%d pathways pooled\nJ = %.2f", nrow(per_path), pool_j),
           size = 2.5, colour = "grey25", vjust = 1, lineheight = 0.9) +
  scale_fill_manual(values = REGION_COLS, guide = "none") +
  coord_fixed(xlim = c(-1.6, 1.6), ylim = c(-1.6, 1.6), clip = "off") +
  theme_void(base_size = config$base_size) +
  theme(plot.margin = margin(4, 4, 4, 4))

class_levels <- c(config$classes$class, "Other")
class_cols <- setNames(c(unlist(colors[config$classes$colour]), "grey85"), class_levels)
class_df <- pooled |>
  dplyr::count(region, class) |>
  group_by(region) |> dplyr::mutate(prop = n / sum(n), n_region = sum(n)) |> ungroup() |>
  dplyr::mutate(class = factor(class, levels = rev(class_levels)))
p_class <- ggplot(class_df, aes(prop, region, fill = class)) +
  geom_col(width = 0.7, colour = "white", linewidth = 0.2) +
  geom_text(data = distinct(class_df, region, n_region), aes(1.02, region, label = paste0("n=", n_region)),
            inherit.aes = FALSE, hjust = 0, size = 2.6) +
  scale_fill_manual(values = class_cols, breaks = intersect(class_levels, unique(as.character(class_df$class))), name = NULL) +
  scale_x_continuous(labels = percent, expand = expansion(mult = c(0, 0.16)), breaks = c(0, 0.5, 1)) +
  coord_cartesian(clip = "off") +
  scale_y_discrete(limits = rev(REGION_LEVELS)) +
  labs(x = "Share of leading-edge proteins", y = NULL) +
  theme_cr(base_size = config$base_size, title_hjust = 0) +
  theme(axis.text = element_text(colour = "black"),
        legend.position = "right", legend.key.size = unit(0.7, "lines"),
        legend.text = element_text(size = config$base_size - 1.5))

p_pool <- p_pool_venn + p_class + plot_layout(widths = c(1, 1.6))
out <- file.path(config$fig_dir, paste0(config$out_stem, "_pooled"))
ggsave(paste0(out, ".pdf"), p_pool, width = config$pooled_fig_w, height = config$pooled_fig_h, device = cairo_pdf)
ggsave(paste0(out, ".png"), p_pool, width = config$pooled_fig_w, height = config$pooled_fig_h, dpi = 300, bg = "white")

# --- 5b: Member-level statistics ---------------------------------------------
# ranked proteins as in 02_blood_robust_contrasts_muscle.R (non-NA t + Ensembl,
# one row per Ensembl ID)
t_col <- paste0("t_", config$ranking)
ranked <- rob$protein_table |>
  filter(contrast %in% names(config$contrasts), !is.na(.data[[t_col]]), !is.na(Ensembl)) |>
  transmute(contrast, Ensembl, gene, t = .data[[t_col]]) |>
  group_by(contrast) |> distinct(Ensembl, .keep_all = TRUE) |> ungroup()
stats_wide <- ranked |>
  dplyr::select(-gene) |>
  pivot_wider(names_from = contrast, values_from = t, names_prefix = "t_") |>
  left_join(ranked |> distinct(Ensembl, gene), by = "Ensembl") |>
  distinct(Ensembl, .keep_all = TRUE)

# rebuild full member lists (Ensembl) for the selected pathways
members_raw <- list()
go_ids <- both$ID[str_starts(both$database, "GO:")]
if (length(go_ids)) {
  go_map <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db::org.Hs.eg.db, keys = go_ids,
                                                   keytype = "GOALL", columns = "ENSEMBL"))
  for (id in go_ids) members_raw[[id]] <- unique(na.omit(go_map$ENSEMBL[go_map$GOALL == id]))
}
msig_dbs <- c(Hallmark = "H", Reactome = "C2")
need_msig <- both |> filter(database %in% names(msig_dbs))
if (nrow(need_msig)) {
  if (!requireNamespace("msigdbr", quietly = TRUE)) {
    warning("msigdbr not installed -- skipping member scatter for: ",
            paste(need_msig$Description, collapse = ", "))
  } else {
    msig <- list(Hallmark = msigdbr::msigdbr(collection = "H"),
                 Reactome = msigdbr::msigdbr(collection = "C2", subcollection = "CP:REACTOME"))
    for (i in seq_len(nrow(need_msig))) {
      s <- msig[[need_msig$database[i]]]
      members_raw[[need_msig$ID[i]]] <- unique(s$ensembl_gene[s$gs_name == need_msig$ID[i]])
    }
  }
}

le_ids <- gsea |>
  filter(ranking == config$ranking, contrast %in% names(config$contrasts)) |>
  semi_join(both, by = c("database", "ID")) |>
  transmute(contrast, ID, NES, setSize, ids = str_split(core_enrichment, "/"))

member_stats <- per_path |>
  filter(ID %in% names(members_raw)) |>
  dplyr::select(database, ID, name, title) |>
  dplyr::mutate(data = map(ID, \(id) {
    le_c <- le_ids$ids[le_ids$ID == id & le_ids$contrast == "Cancer"][[1]]
    le_t <- le_ids$ids[le_ids$ID == id & le_ids$contrast == "Training"][[1]]
    # leading-edge proteins are members by definition, whatever the annotation version
    stats_wide |>
      filter(Ensembl %in% union(members_raw[[id]], c(le_c, le_t)), !is.na(t_Cancer), !is.na(t_Training)) |>
      dplyr::mutate(in_cancer = Ensembl %in% le_c, in_train = Ensembl %in% le_t)
  })) |>
  unnest(data) |>
  dplyr::mutate(status = factor(case_when(in_cancer & in_train ~ "Both",
                                          in_cancer ~ "CRC vs CTL only",
                                          in_train  ~ "Training only",
                                          TRUE      ~ "Neither"),
                                levels = c("Both", "CRC vs CTL only", "Training only", "Neither")))

# size check: rebuilt members vs GSEA setSize (small differences can come from
# duplicate-Ensembl tie-breaking; large ones mean a different gene-set version)
size_check <- member_stats |>
  dplyr::count(ID, name = "n_rebuilt") |>
  left_join(le_ids |> filter(contrast == "Cancer") |> dplyr::select(ID, setSize), by = "ID") |>
  dplyr::mutate(diff = n_rebuilt - setSize)
if (any(abs(size_check$diff) > 2)) {
  warning("Rebuilt member counts differ from GSEA setSize by > 2 for: ",
          paste(size_check$ID[abs(size_check$diff) > 2], collapse = ", "),
          " -- gene-set versions may differ from the robust GSEA run.")
}

# leading-edge cut-off in each contrast = the least extreme t inside its leading edge
nes_sign <- le_ids |> transmute(ID, contrast, sgn = sign(NES))
cutoffs <- member_stats |>
  group_by(ID, title) |>
  summarise(cut_cancer = { s <- nes_sign$sgn[nes_sign$ID == ID[1] & nes_sign$contrast == "Cancer"]
                           x <- t_Cancer[in_cancer]; if (s > 0) min(x) else max(x) },
            cut_train  = { s <- nes_sign$sgn[nes_sign$ID == ID[1] & nes_sign$contrast == "Training"]
                           x <- t_Training[in_train]; if (s > 0) min(x) else max(x) },
            r = stats::cor(t_Cancer, t_Training, method = "spearman"),
            .groups = "drop")

# where do one-leading-edge proteins sit in the OTHER contrast?
OTHER_LEVELS <- c("Same direction, below cut-off", "Weakly opposite (-1 to 0)", "Clearly opposite (t < -1)")
concord <- member_stats |>
  filter(status %in% c("CRC vs CTL only", "Training only")) |>
  left_join(nes_sign |> pivot_wider(names_from = contrast, values_from = sgn, names_prefix = "sgn_"), by = "ID") |>
  left_join(cutoffs |> dplyr::select(ID, cut_cancer, cut_train), by = "ID") |>
  dplyr::mutate(t_other   = if_else(status == "CRC vs CTL only", t_Training * sgn_Training, t_Cancer * sgn_Cancer),
                cut_other = if_else(status == "CRC vs CTL only", cut_train * sgn_Training, cut_cancer * sgn_Cancer),
                other = factor(case_when(t_other > 0                    ~ OTHER_LEVELS[1],
                                         t_other >= -config$opposite_t  ~ OTHER_LEVELS[2],
                                         TRUE                           ~ OTHER_LEVELS[3]),
                               levels = OTHER_LEVELS))
concord_sum <- concord |>
  dplyr::count(ID, title, name, status, other, .drop = FALSE) |>
  filter(!is.na(title)) |>
  group_by(ID, status) |> dplyr::mutate(prop = n / sum(n), n_group = sum(n)) |> ungroup() |>
  filter(n_group > 0)

if (nrow(member_stats) > 0) {
  STATUS_COLS <- c("Both" = colors$purple, "CRC vs CTL only" = colors$orange,
                   "Training only" = colors$blue, "Neither" = "grey80")
  path_levels <- per_path$title[per_path$title %in% member_stats$title]
  ms_plot <- member_stats |> dplyr::mutate(title = factor(title, levels = path_levels)) |>
    arrange(dplyr::desc(status))   # draw "Neither" first, "Both" on top
  cut_plot <- cutoffs |> dplyr::mutate(title = factor(title, levels = path_levels))
  ann <- concord |>
    group_by(title, status) |>
    summarise(same = mean(t_other > 0), .groups = "drop") |>
    pivot_wider(names_from = status, values_from = same) |>
    left_join(cutoffs |> dplyr::select(title, r), by = "title") |>
    dplyr::mutate(title = factor(title, levels = path_levels),
                  lab = sprintf("rho = %.2f\nCRC-only: %.0f%% up w/ training\nTrain-only: %.0f%% up in CRC",
                                r, 100 * coalesce(`CRC vs CTL only`, NA_real_), 100 * coalesce(`Training only`, NA_real_)))
  lim <- max(abs(c(ms_plot$t_Cancer, ms_plot$t_Training)), na.rm = TRUE) * 1.05

  p_scatter <- ggplot(ms_plot, aes(t_Cancer, t_Training)) +
    geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
    geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
    geom_vline(data = cut_plot, aes(xintercept = cut_cancer), linetype = "22", colour = colors$orange, linewidth = 0.4) +
    geom_hline(data = cut_plot, aes(yintercept = cut_train), linetype = "22", colour = colors$blue, linewidth = 0.4) +
    geom_point(aes(colour = status), size = 0.9, alpha = 0.85) +
    # notes in the bottom-left quadrant (least crowded: neither leading edge)
    geom_label(data = ann, aes(x = -lim, y = -lim, label = lab), hjust = 0, vjust = 0,
               size = 1.75, lineheight = 0.9, colour = "grey20", fill = alpha("white", 0.8),
               label.size = 0, label.padding = unit(1.5, "pt"), inherit.aes = FALSE) +
    scale_colour_manual(values = STATUS_COLS, name = "Leading edge:", drop = FALSE) +
    scale_x_continuous(limits = c(-lim, lim)) + scale_y_continuous(limits = c(-lim, lim)) +
    coord_fixed() +
    facet_wrap(~ title, ncol = config$scatter_ncol) +
    labs(x = "t, CRC vs CTL", y = "t, CRC+RET vs CRC",
         caption = "Each point = one measured pathway member. Dashed lines = leading-edge cut-off in each contrast (orange = CRC vs CTL, blue = training).") +
    theme_cr(base_size = config$base_size, title_hjust = 0) +
    theme(axis.text = element_text(colour = "black", size = config$base_size - 2),
          strip.text = element_text(size = config$base_size - 2, face = "bold", lineheight = 0.9),
          strip.background = element_blank(),
          panel.border = element_rect(fill = NA, colour = "grey70", linewidth = 0.3),
          legend.position = "bottom", legend.title = element_text(face = "bold", size = config$base_size - 1),
          legend.text = element_text(size = config$base_size - 1),
          plot.caption = element_text(size = config$base_size - 2, colour = "grey30", hjust = 0),
          plot.caption.position = "plot") +
    guides(colour = guide_legend(override.aes = list(size = 2.2, alpha = 1)))
  n_rows_s <- ceiling(length(path_levels) / config$scatter_ncol)
  out <- file.path(config$fig_dir, paste0(config$out_stem, "_member_scatter"))
  ggsave(paste0(out, ".pdf"), p_scatter, width = config$scatter_fig_w, height = 1 + config$scatter_row_h * n_rows_s, device = cairo_pdf)
  ggsave(paste0(out, ".png"), p_scatter, width = config$scatter_fig_w, height = 1 + config$scatter_row_h * n_rows_s, dpi = 300, bg = "white")

  # concordance summary: one-leading-edge proteins, their t in the other contrast
  OTHER_COLS <- setNames(c(colors$green, "grey75", colors$red), OTHER_LEVELS)
  cs_plot <- concord_sum |>
    dplyr::mutate(name = factor(name, levels = rev(per_path$name)),
                  status = factor(status, levels = c("CRC vs CTL only", "Training only"),
                                  labels = c("In CRC vs CTL leading edge only\n(t in training contrast)",
                                             "In training leading edge only\n(t in CRC vs CTL)")))
  p_concord <- ggplot(cs_plot, aes(prop, name, fill = other)) +
    geom_col(width = 0.75, colour = "white", linewidth = 0.2) +
    geom_text(data = distinct(cs_plot, name, status, n_group), aes(1.02, name, label = paste0("n=", n_group)),
              inherit.aes = FALSE, hjust = 0, size = 2.3) +
    facet_wrap(~ status) +
    scale_fill_manual(values = OTHER_COLS, name = NULL) +
    scale_x_continuous(labels = percent, breaks = c(0, 0.5, 1), expand = expansion(mult = c(0, 0.15))) +
    coord_cartesian(clip = "off") +
    labs(x = "Share of proteins", y = NULL) +
    theme_cr(base_size = config$base_size, title_hjust = 0) +
    theme(axis.text = element_text(colour = "black"),
          strip.text = element_text(face = "bold", size = config$base_size - 1, lineheight = 0.9),
          strip.background = element_blank(),
          legend.position = "bottom", legend.text = element_text(size = config$base_size - 1.5),
          legend.key.size = unit(0.7, "lines"),
          panel.spacing = unit(14, "pt"))
  out <- file.path(config$fig_dir, paste0(config$out_stem, "_concordance"))
  h_c <- 1.1 + 0.22 * length(unique(cs_plot$name))
  ggsave(paste0(out, ".pdf"), p_concord, width = config$concord_fig_w, height = h_c, device = cairo_pdf)
  ggsave(paste0(out, ".png"), p_concord, width = config$concord_fig_w, height = h_c, dpi = 300, bg = "white")
}

# --- 6: Excel export ---------------------------------------------------------
collapse <- \(x) map_chr(x, \(g) paste(sort(g), collapse = ", "))
wb <- createWorkbook()
addWorksheet(wb, "per_pathway")
writeData(wb, "per_pathway", per_path |>
            transmute(database, ID, pathway = name, setSize, n_cancer, n_train, n_shared,
                      n_cancer_only, n_train_only, n_neither, jaccard, p_overlap,
                      shared = collapse(shared), CRCvCTL_only = collapse(cancer_only),
                      training_only = collapse(train_only)))
addWorksheet(wb, "pooled_proteins")
writeData(wb, "pooled_proteins", pooled |> arrange(region, class, dplyr::desc(n_pathways), gene))
addWorksheet(wb, "class_by_region")
writeData(wb, "class_by_region", class_df |> dplyr::mutate(class = as.character(class)) |>
            arrange(region, dplyr::desc(n)) |> dplyr::select(region, class, n, prop))
addWorksheet(wb, "member_stats")
writeData(wb, "member_stats", member_stats |>
            transmute(database, ID, pathway = name, gene, Ensembl, t_CRCvCTL = t_Cancer,
                      t_CRCRETvCRC = t_Training, in_CRCvCTL_LE = in_cancer, in_training_LE = in_train, status) |>
            arrange(pathway, status, dplyr::desc(t_CRCvCTL)))
addWorksheet(wb, "one_LE_concordance")
writeData(wb, "one_LE_concordance", concord_sum |> transmute(pathway = name, status, other_contrast = other, n, prop))
addWorksheet(wb, "cutoffs_size_check")
writeData(wb, "cutoffs_size_check", cutoffs |> dplyr::select(-title) |> left_join(size_check, by = "ID"))
addWorksheet(wb, "README")
writeData(wb, "README", tibble(Note = c(
  "Pathways blood-robust and up in both CRC vs CTL and CRC+RET vs CRC (as fig_99_L).",
  sprintf("Leading edge = GSEA core_enrichment from the '%s' ranking (02_blood_robust_contrasts_muscle.R), mapped to gene symbols.", config$ranking),
  "jaccard = shared / union of the two leading edges. p_overlap = hypergeometric P(overlap >= observed) given each leading-edge size and the pathway's measured members (setSize); small p = more overlap than chance.",
  "Protein classes are a rule-based grouping by gene symbol (config$classes) to read the regions, not a curated annotation -- check 'Other'.",
  "member_stats: every measured pathway member (rebuilt from msigdbr / org.Hs.eg.db GOALL, intersected with ranked proteins) with limma t in both contrasts and leading-edge status. cutoffs_size_check: leading-edge cut-off (least extreme t inside each leading edge), Spearman rho across members, and rebuilt size vs GSEA setSize.",
  "one_LE_concordance: proteins in only one leading edge, classified by their t in the OTHER contrast (sign-aligned to that contrast's NES): same direction but below that contrast's leading-edge cut-off (t > 0), weakly opposite (-1 <= t <= 0), clearly opposite (t < -1).",
  paste("Generated by fig_99_N_leading_edge_overlap.R on", Sys.Date())
)))
saveWorkbook(wb, file.path(config$data_dir, paste0(config$out_stem, "_overlap.xlsx")), overwrite = TRUE)

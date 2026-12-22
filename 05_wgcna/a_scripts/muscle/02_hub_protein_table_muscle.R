# ============================================================
# Hub protein table — Muscle WGCNA
# CR Proteomics
#
# Top 10 hub proteins per module (highest kME with their own module), with
# the limma statistics for each named contrast:
#   Cancer   = CRC vs CTL       (CRC_T1 - CTL_T1)
#   Residual = CRC+RET vs CTL   (CRC_T2 - CTL_T1)
#   Training = CRC+RET vs CRC   (CRC_T2 - CRC_T1)
# Stats per contrast: logFC, P.Value, Pi.Val, adj.P.Val (BH FDR).
#
# INPUTS
#   05_wgcna/c_data/muscle/01_network/hub_proteins_muscle.xlsx
#     (written by 01_wgcna_muscle.R, section 5b -- the hub list is read from
#      there, not recomputed, so the table always matches the network)
#   05_wgcna/c_data/muscle/01_network/module_membership_muscle.xlsx
#     (module sizes, for ordering modules largest -> smallest)
#   03_differential_abundance/c_data/muscle/limma_results_all_muscle_cv.xlsx
#     (blood_pct-adjusted limma model -- the same adjustment the network
#      was built on)
#
# OUTPUT
#   05_wgcna/c_data/muscle/01_network/hub_protein_table_muscle.xlsx
#     README     -- what each sheet / column is
#     Hub_table  -- one row per hub protein; per contrast: logFC, p, Pi, FDR
#                   (two-row header: contrast over its four stats)
#     Hub_long   -- same data, one row per protein x contrast
# ============================================================

# ---- 0. Setup ----
setwd(rprojroot::find_rstudio_root_file())
if (!requireNamespace("pacman", quietly = TRUE)) install.packages("pacman")
pacman::p_load(readxl, dplyr, tidyr, purrr, tibble, openxlsx)

# ---- 1. Config ----
config <- list(
  hub_xlsx    = "05_wgcna/c_data/muscle/01_network/hub_proteins_muscle.xlsx",
  module_xlsx = "05_wgcna/c_data/muscle/01_network/module_membership_muscle.xlsx",
  limma_xlsx  = "03_differential_abundance/c_data/muscle/limma_results_all_muscle_cv.xlsx",
  out_xlsx    = "05_wgcna/c_data/muscle/01_network/hub_protein_table_muscle.xlsx",
  n_hub       = 10,     # hubs per module (the hub file holds the top 10)
  sig_thresh  = 0.05    # bold a cell when its p / Pi / FDR is below this
)

CONTRASTS <- c(Cancer   = "CRC vs CTL",
               Residual = "CRC+RET vs CTL",
               Training = "CRC+RET vs CRC")
STATS <- c(logFC = "logFC", P.Value = "p", Pi.Val = "Π", adj.P.Val = "FDR")

# ---- 2. Load ----
hubs <- read_excel(config$hub_xlsx)                 # protein, gene, module, kME_own_module, r_blood_raw
module_sizes <- read_excel(config$module_xlsx) %>%
  filter(module != "grey") %>%
  count(module, name = "module_size") %>%
  arrange(desc(module_size))

limma <- map_dfr(names(CONTRASTS), function(ctr) {
  read_excel(config$limma_xlsx, sheet = ctr) %>%
    transmute(protein = uniprot, contrast = ctr,
              logFC, P.Value, Pi.Val, adj.P.Val)
})

# ---- 3. Hub table ----
hub_long <- hubs %>%
  left_join(module_sizes, by = "module") %>%
  mutate(module = factor(module, levels = module_sizes$module)) %>%
  group_by(module) %>%
  arrange(desc(kME_own_module), .by_group = TRUE) %>%
  slice_head(n = config$n_hub) %>%
  mutate(hub_rank = row_number()) %>%
  ungroup() %>%
  left_join(limma, by = "protein", relationship = "one-to-many") %>%
  mutate(contrast = factor(contrast, levels = names(CONTRASTS)),
         contrast_label = unname(CONTRASTS[as.character(contrast)])) %>%
  arrange(module, hub_rank, contrast)

missing <- hub_long %>% filter(is.na(contrast)) %>% pull(gene)
if (length(missing)) warning("Hub proteins with no limma results: ", paste(missing, collapse = ", "))

hub_wide <- hub_long %>%
  dplyr::select(module, module_size, hub_rank, gene, protein, kME = kME_own_module,
                contrast, all_of(names(STATS))) %>%
  pivot_wider(names_from = contrast, values_from = all_of(names(STATS)),
              names_glue = "{contrast}_{.value}") %>%
  dplyr::select(module, module_size, hub_rank, gene, protein, kME,
                all_of(as.vector(outer(names(STATS), names(CONTRASTS),
                                       function(s, c) paste(c, s, sep = "_")))) ) %>%
  mutate(module = as.character(module))

cat(sprintf("%d hub proteins across %d modules\n", nrow(hub_wide), n_distinct(hub_wide$module)))
print(hub_wide %>% count(module, module_size, name = "n_hubs"))

# ---- 4. Write workbook ----
wb <- createWorkbook()
hdr_style  <- createStyle(textDecoration = "bold", halign = "center", valign = "center",
                          border = "Bottom", wrapText = TRUE)
ctr_style  <- createStyle(textDecoration = "bold", halign = "center", fgFill = "#EDEDED")
lfc_style  <- createStyle(numFmt = "0.00", halign = "center")
p_style    <- createStyle(numFmt = "[<0.001]0.0E+00;0.000", halign = "center")   # < 0.001 in scientific
kme_style  <- createStyle(numFmt = "0.00", halign = "center")
sig_style  <- createStyle(textDecoration = "bold")
gene_style <- createStyle(textDecoration = "italic")

# README
readme <- tibble(
  Item = c("Hub proteins", "Modules", "Contrasts", "Statistics", "Bold cells", "Source", "Generated"),
  Description = c(
    sprintf("Top %d proteins per module by kME with their own module (correlation of the protein with the module eigengene), from 01_wgcna_muscle.R section 5b. Network built on blood-adjusted data; grey (unassigned) excluded.", config$n_hub),
    "Ordered largest to smallest (module_size = number of member proteins).",
    paste(sprintf("%s = %s", names(CONTRASTS), CONTRASTS), collapse = "; "),
    "logFC = log2 fold change; p = limma moderated p-value; Π = Pi-value (p^|logFC|); FDR = BH-adjusted p-value. Blood-adjusted limma model (blood_pct covariate), matching the network.",
    sprintf("p, Π or FDR < %.2f.", config$sig_thresh),
    paste(config$hub_xlsx, config$limma_xlsx, sep = "; "),
    paste("02_hub_protein_table_muscle.R on", Sys.Date())
  )
)
addWorksheet(wb, "README")
writeData(wb, "README", readme)
addStyle(wb, "README", hdr_style, rows = 1, cols = 1:2, gridExpand = TRUE)
setColWidths(wb, "README", cols = 1:2, widths = c(16, 120))

# Hub_table: row 1 = contrast labels merged over their stats, row 2 = column names
sh <- "Hub_table"
addWorksheet(wb, sh)
id_cols <- c(module = "Module", module_size = "Module size", hub_rank = "Hub rank",
             gene = "Gene", protein = "UniProt", kME = "kME")
n_id <- length(id_cols); n_st <- length(STATS)
row2 <- c(unname(id_cols), rep(unname(STATS), length(CONTRASTS)))
writeData(wb, sh, t(row2), startRow = 2, colNames = FALSE)
for (i in seq_along(CONTRASTS)) {
  c0 <- n_id + (i - 1) * n_st + 1
  writeData(wb, sh, CONTRASTS[[i]], startRow = 1, startCol = c0)
  mergeCells(wb, sh, cols = c0:(c0 + n_st - 1), rows = 1)
  addStyle(wb, sh, ctr_style, rows = 1, cols = c0:(c0 + n_st - 1), gridExpand = TRUE)
}
for (j in seq_len(n_id)) mergeCells(wb, sh, cols = j, rows = 1:2)
writeData(wb, sh, t(unname(id_cols)), startRow = 1, colNames = FALSE)
addStyle(wb, sh, hdr_style, rows = 2, cols = seq_along(row2), gridExpand = TRUE, stack = TRUE)
addStyle(wb, sh, hdr_style, rows = 1, cols = seq_len(n_id), gridExpand = TRUE, stack = TRUE)

writeData(wb, sh, hub_wide, startRow = 3, colNames = FALSE)
rows <- 3:(nrow(hub_wide) + 2)
addStyle(wb, sh, gene_style, rows = rows, cols = 4, gridExpand = TRUE)
addStyle(wb, sh, createStyle(halign = "center"), rows = rows, cols = 2:3, gridExpand = TRUE)
addStyle(wb, sh, kme_style,  rows = rows, cols = 6, gridExpand = TRUE)
for (i in seq_along(CONTRASTS)) {
  c0 <- n_id + (i - 1) * n_st
  addStyle(wb, sh, lfc_style, rows = rows, cols = c0 + 1, gridExpand = TRUE)
  addStyle(wb, sh, p_style,   rows = rows, cols = c0 + 2:n_st, gridExpand = TRUE)
  for (k in 2:n_st) {   # bold significant p / Pi / FDR
    sig_rows <- rows[which(hub_wide[[c0 + k]] < config$sig_thresh)]
    if (length(sig_rows)) addStyle(wb, sh, sig_style, rows = sig_rows, cols = c0 + k, stack = TRUE)
  }
}
# shade each module's rows with its module colour (light tint), for scanning
for (m in unique(hub_wide$module)) {
  r <- rows[hub_wide$module == m]
  tint <- grDevices::rgb(t(grDevices::col2rgb(m) / 255 * 0.3 + 0.7))   # 30% module colour, 70% white
  addStyle(wb, sh, createStyle(fgFill = tint, textDecoration = "bold"), rows = r, cols = 1, stack = TRUE)
}
setColWidths(wb, sh, cols = seq_along(row2),
             widths = c(11, 8, 6, 11, 10, 6, rep(c(7, 7, 7, 7), length(CONTRASTS))))
freezePane(wb, sh, firstActiveRow = 3, firstActiveCol = 5)
pageSetup(wb, sh, orientation = "landscape", fitToWidth = TRUE, fitToHeight = FALSE,
          printTitleRows = 1:2)

# Hub_long
addWorksheet(wb, "Hub_long")
writeData(wb, "Hub_long", hub_long %>%
            transmute(module = as.character(module), module_size, hub_rank, gene, protein,
                      kME = kME_own_module, r_blood_raw, contrast = as.character(contrast),
                      contrast_label, logFC, P.Value, Pi.Val, adj.P.Val))
addStyle(wb, "Hub_long", hdr_style, rows = 1, cols = 1:13, gridExpand = TRUE)
freezePane(wb, "Hub_long", firstActiveRow = 2)

saveWorkbook(wb, config$out_xlsx, overwrite = TRUE)
message("Hub protein table written to ", config$out_xlsx)

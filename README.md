# CRC_proteomics_2026

Skeletal muscle and plasma proteomics of colorectal cancer (CRC) survivors before and after 10 weeks of resistance exercise training (RET) compared with a cohort of non-cancer healthy controls (CTL) matched for age, sex and BMI.

This repository holds the complete R analysis pipeline. It runs from the raw protein intensities to the manuscript figures and the supplemental figure PDF.

---

## Study design and contrasts

| Group | Code in the data | Description |
|---|---|---|
| CTL | `CTL_T1` | Healthy controls, single visit |
| CRC | `CRC_T1` (`SURV_T1`) | CRC survivors before training |
| CRC+RET | `CRC_T2` (`SURV_T2`) | The same survivors after 10 weeks of RET |

Survivors were randomized to creatine (CRE) or placebo (PLA). Both tissues were analyzed separately, with the same contrasts.

**Main contrasts** (`cancer_time` grouping), used throughout the manuscript:

| Name | Contrast | Question |
|---|---|---|
| **Cancer** | `CRC_T1 − CTL_T1` | How do survivors differ from controls at baseline? |
| **Residual** | `CRC_T2 − CTL_T1` | What difference from controls remains after training? |
| **Training** | `CRC_T2 − CRC_T1` | What does training change in survivors (paired)? |

**Supplement contrasts** (`supp_time` grouping, survivors only, from parent trial):
- `Baseline_supp` (CRE_T1 − PLA_T1)
- `Post_training_supp` (CRE_T2 − PLA_T2)
- `Training_CRE`, `Training_PLA`
- `Interaction_supp`: (CRE_T2 − CRE_T1) − (PLA_T2 − PLA_T1)

**Significance thresholds.** Results are reported at three thresholds, each at 0.05:
- nominal *p*;
- **Π** = *p*^|logFC| (Xiao et al. 2014, *Bioinformatics*), which combines effect size and significance;
- **FDR** (Benjamini–Hochberg).

These thresholds are not nested: a protein can pass Π with *p* ≥ 0.05 when |logFC| > 1.

---

## Repository layout

```
00_input/                  raw data, sample metadata and annotation resources
01_normalization/          filtering, contaminant removal, normalization, QC
02_imputation/             missing-value imputation
03_differential_abundance/ limma models and contrasts
04_pathway_analysis/       GSEA / ORA and pathway consolidation
05_wgcna/                  co-expression network analysis (muscle)
06_fry/                    fry rotation test for reversal of the cancer signature
07_figures/                manuscript figures 1–6, shared figure theme, tables
08_supplements/            supplemental figures and the combined supplemental PDF
CRC_pro.Rproj              RStudio project; this folder is the project root
```

**Inside each analysis step.** Every step uses the same layout:

```
NN_step/
  a_scripts/<tissue>/   scripts (muscle/ and plasma/ where both tissues are analyzed)
  b_reports/<tissue>/   human-readable outputs: PDFs, PNGs, report workbooks
  c_data/<tissue>/      machine-readable outputs that later steps read (RDS, xlsx, csv)
```

**Inside each figure folder.** Each folder in `07_figures/` and `08_supplements/` follows the same idea:
- `a_scripts/` holds the script that builds the figure.
- `b_figures/` holds the figure as a PDF, a 600-dpi PNG, and `<fig>_legend_notes.txt` (subtitle and method notes for writing the legend).
- `c_data/` holds `<fig>_data.xlsx`. This workbook has a README sheet and one sheet per panel with the numbers behind the panel. It also has identity-level sheets that list the proteins and pathways behind each count.

**Script conventions.**
- Every script sets the working directory to the project root with `rprojroot::find_rstudio_root_file()`, so it runs from anywhere inside the project.
- Every script loads its packages with `pacman::p_load()`.
- Input and output paths and analysis settings are in a `config` list at the top of the script.
- Scripts are organized in numbered sections.

---

## Running the pipeline

Open `CRC_pro.Rproj` in RStudio (or set the working directory to this folder). Then run the scripts in the order below. Each script reads only from earlier steps.

| Step | Script(s) | Main outputs |
|---|---|---|
| 1 | `01_normalization/a_scripts/<tissue>/01_normalization_<tissue>.R`, then `02_normalization_reports_<tissue>.R` | Normalized DAList (RDS/csv) and QC reports |
| 2 | `02_imputation/a_scripts/<tissue>/01_impute_<tissue>.R`, then `02_impute_<tissue>_reports.R` | Imputed DAList and imputation QC |
| 3 | `03_differential_abundance/a_scripts/muscle/01_DA_analysis_muscle_FINAL.R`, `plasma/01_DA_analysis_plasma.R` | `limma_results_all_<tissue>[_cv].xlsx` |
| 4 | `04_pathway_analysis/a_scripts/<tissue>/01_GSEA_ORA_<tissue>.R`, then `02_gsea_pathway_consolidation_FINAL.R` | Per-contrast GSEA RDS files and `gsea_consolidated/gsea_pathway_data_consolidated.rds` |
| 5 | `05_wgcna/a_scripts/muscle/01_wgcna_muscle.R`, then `02_hub_protein_table_muscle.R` | `report_data_muscle.rds`, module tables, hub protein table |
| 6 | `06_fry/a_scripts/<tissue>/01_fry_analysis_<tissue>_FINAL.R` | fry reversal results |
| 7 | `07_figures/fig_0N_*/a_scripts/fig_0N.R`, `07_figures/tables/a_scripts/table_0N.R` | Manuscript figures 1–6 and tables |
| 8 | `08_supplements/supp_*/a_scripts/*.R`, then `08_supplements/build_supplemental_pdf.R` | Supplemental figures and `Supplemental_Figures_CRC_Proteomics.pdf` |

The shared figure theme is `07_figures/a_scripts/00_theme.R`. All figure scripts load it. It sets the colours, the journal sizes (178 mm full width), `theme_fig()`, the panel-title helpers and `fig_save()`.

### Software

The pipeline was developed in R 4.x with RStudio. `pacman::p_load()` installs missing CRAN packages automatically. The packages that are not on CRAN have to be installed once by hand:

```r
install.packages(c("pacman", "BiocManager", "remotes"))
BiocManager::install(c("limma", "clusterProfiler", "ReactomePA", "org.Hs.eg.db",
                       "GO.db", "GSEABase", "AnnotationDbi", "Biobase"))
remotes::install_github("ByrumLab/proteoDA")
install.packages(c("imp4p", "WGCNA"))   # WGCNA needs the Bioconductor packages above
```

The other main packages come from CRAN:
- tidyverse components (dplyr, tidyr, purrr, readr, readxl, stringr, tibble)
- ggplot2 and its extensions (patchwork, cowplot, ggrepel, ggh4x, ggnewscale, ggtext)
- msigdbr
- lme4, lmerTest and emmeans
- pROC
- openxlsx and writexl
- qpdf and pdftools

**Offline GO resources.** GO resources are stored in `00_input/resources/`, so pathway analysis does not depend on BioMart or live web services:
- `goslim_generic.obo`
- an `org.Hs.eg.db` GO:BP snapshot

---

## Analyses

### 1. Normalization and QC (`01_normalization`)
- Raw intensities and sample metadata are assembled into a **proteoDA** DAList.
- Proteins are filtered in this order:
  - **Muscle only:** Human Protein Atlas (HPA) contaminant classification, keeping proteins detected in muscle.
  - Keratins removed.
  - Blood-specific proteins on the blacklist removed.
  - Samples with a high blood-to-muscle marker ratio removed (`B_M_ratio > 15`).
  - Missingness filter (50%).
- Outlier samples are flagged using robust distance and Mahalanobis criteria.
- Data are normalized with **cyclic loess**.
- The report scripts write the QC outputs: filtering summaries, missingness, PCA before and after normalization, outlier diagnostics, CVs and the muscle blood-contamination report.

**Blood contamination (muscle).** Each muscle sample's blood content (`blood_pct`, the share of total intensity coming from blood marker proteins) is estimated during normalization. Blood content differs systematically between survivors and controls, so `blood_pct` is a covariate in the muscle models (see step 3).

### 2. Imputation (`02_imputation`)
Missing values are imputed with **imp4p** `impute.mi()`, which uses a mixture of two models (Giai Gianetto et al. 2020):
- MNAR values (missing because the protein is below detection) are imputed with `impute.igcda`.
- MCAR values (missing at random) are imputed with `impute.mle`.

The muscle script includes a Monte Carlo convergence check that was used to choose the number of iterations. The report scripts compare observed and imputed distributions and PCA before and after imputation.

### 3. Differential abundance (`03_differential_abundance`)
- Models are fit with **limma** through proteoDA as `~ 0 + group + (1 | pid)`. Repeated measures within a participant are handled with `duplicateCorrelation`.
- **Muscle:** the model is run without covariates, with `blood_pct`, and with `B_M_ratio`. The **`blood_pct` model (`limma_results_all_muscle_cv.xlsx`) is the primary model** that every downstream analysis and figure uses. The other models feed the blood-sensitivity supplement.
- **Plasma:** no covariates (`limma_results_all_plasma.xlsx`).
- The output workbooks have one sheet per contrast with logFC, *t*, *p*, FDR, Π, and per-protein correlations with blood content.
- `01b_sensitivity_DA_analysis_muscle.R` and `02_CREvPLA_check.R` are additional checks (the blood-covariate sensitivity and CRE vs PLA concordance).

### 4. Pathway analysis (`04_pathway_analysis`)
**GSEA** (clusterProfiler) is run on every contrast:
- Proteins are ranked by the limma *t*-statistic.
- Databases: GO:BP, GO:CC, GO:MF, GO Slim (generic), KEGG, Reactome and MSigDB Hallmark.
- Gene-set size is limited to 15–500 proteins; the random seed is 26; *p*-values are BH-adjusted.
- **ORA** of significant proteins is run in the same script.

**`02_gsea_pathway_consolidation_FINAL.R`** gathers every tissue × database × contrast result into one table and flags pathways with FDR < 0.05. It then applies a **greedy redundancy filter** within each tissue and database, to the significant pathways pooled across the contrasts of a family (main or supplement contrasts). Pathways are ranked by significance, and a pathway is dropped when its gene set overlaps an already-kept, more significant pathway (Jaccard index ≥ 0.5 or overlap coefficient ≥ 0.5), so near-duplicate terms are not counted twice.

All figures that count or show pathways read the consolidated RDS, so they use the same definition of a significant, non-redundant pathway. The script also writes report workbooks with the leading-edge proteins for each pathway and contrast.

### 5. WGCNA (`05_wgcna`, muscle)
- A **signed** co-expression network (soft-threshold power 9) is built on muscle data after `blood_pct` is regressed out. This uses `limma::removeBatchEffect` with group kept in the design, so true group differences are preserved and the network matches the covariate-adjusted limma model.
- The network uses all three groups (CTL, CRC, CRC+RET). An unadjusted reference network is built only for diagnostics.
- **Module eigengenes** (MEs) are compared between groups with linear mixed models (`lmerTest`, random intercept per participant) using the three main contrasts. *p*-values are BH-adjusted across modules within each contrast.
- Further analyses:
  - ME–trait correlations (change in ME vs change in trait; baseline correlations in CRC and in CTL; cancer-history variables)
  - module membership vs gene significance
  - GO ORA per module
  - module preservation in the CRC-only subset (`modulePreservation`)
- `02_hub_protein_table_muscle.R` tabulates the top 10 hub proteins per module (highest kME) with their limma statistics in each contrast.

The plasma WGCNA was exploratory and is not part of this repository.

### 6. Reversal test (`06_fry`)
This step asks whether training reverses the cancer signature, as one pre-specified hypothesis:
- Up and down signature sets are defined from proteins significant in **Cancer** (Π < 0.05, with *p* < 0.05 as a comparison).
- **limma::fry** tests these sets once on **Training**, with an expected direction for each set.
- The script also reports a check for circularity: the correlation of *t*-statistics between the two contrasts, because Cancer and Training share the CRC_T1 samples.
- It also identifies the proteins driving the result and runs leading-edge ORA on them.

---

## Figures (`07_figures`)

| Figure | Folder | Content |
|---|---|---|
| 1 | `fig_01_summary` | Proteome summary: coverage, differentially abundant proteins (DAPs) per contrast at each threshold, significant GSEA pathways, UpSet of contrast overlap, within-group CV |
| 2 | `fig_02_volcano_heat` | Volcano plots (both tissues, three contrasts) and union heatmaps of significant proteins |
| 3 | `fig_03_gsea_pathways` | Top GSEA pathways per contrast, muscle and plasma |
| 4 | `fig_04_reversal` | Reversal of the cancer signature: protein logFC concordance with quadrant ORA, pathway NES concordance, fry reversal test |
| 5 | `fig_05_wgcna` | WGCNA modules: size, eigengene trajectories with contrast brackets, top GO terms, hub proteins |
| 6 | `fig_06_wgcna_traits` | Module eigengene–trait correlation heatmap |

**Tables** (`07_figures/tables`):
- `table_01.R`: Table 1, baseline cohort characteristics (CRC vs CTL, and CRE vs PLA within CRC), from `00_input/muscle/CRm_meta.csv`.
- `table_02.R`: Table 2, body composition, strength and physical function before and after training in the CRC survivors, CRE vs PLA. For each outcome it fits a mixed-model ANOVA (`value ~ group * time + (1 | subject)`, Kenward–Roger df; Time = change with training, Group × Time = supplement effect), with an ANCOVA on POST adjusted for PRE as a secondary analysis. Writes `table_02_phenotype.xlsx`.

Both write to `07_figures/tables/c_data/`.

Each figure folder's main script is `fig_0N.R`. Scripts in the same folder whose names have a suffix (`_style.R`, `_term_labels.R`, panel scripts) are helpers, or older builds kept for reference.

## Supplements (`08_supplements`)

`build_supplemental_pdf.R` combines the supplemental figures and the QC reports from steps 1–2 into one PDF with a table of contents:
- `Supplemental_Figures_CRC_Proteomics.pdf`
- `Supplemental_Figures_Contents.pdf` (the standalone contents)

| Figures | Source | Content |
|---|---|---|
| S1–S2 | `01_normalization` | Normalization summary, muscle and plasma |
| S3 | `01_normalization` | Blood contamination report, muscle |
| S4–S5 | `02_imputation` | Imputation QC, muscle and plasma |
| S6 | `supp_phenotype` | Body composition, strength and physical function before and after training (pooled and by arm) |
| S7 | `supp_supp_groups` | CRE vs PLA: DAPs, volcano plots, training response by arm |
| S8–S9 | `supp_da_sensitivity` | Muscle DA with vs without the `blood_pct` covariate |
| S10–S11 | `supp_variability` | Per-protein and per-sample variability, muscle and plasma |
| S12 | `supp_wgcna` | WGCNA network construction and module preservation, muscle |

---

## Contact

Sam Norton — GitHub [@sc-norton](https://github.com/sc-norton)

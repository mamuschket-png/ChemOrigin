# ==============================================================================
# 500 Electronic SI tables
#
# Combines the SI tables provided as electronic file into one Excel workbook
# (one sheet per table, caption in row 1, table from row 3).
#
# Inputs
#   output/040_canopus_evaluation/x27x_740.compounds.SI.xlsx                        Table SI 1
#   input/500_si_tables/Table SI 2 - Reference Standards.xlsx                        Table SI 2 (compiled manually)
#   output/040_canopus_evaluation/x40a_CCs_xboth.ESI.modes_SI.xlsx                  Table SI 13
#   output/040_canopus_evaluation/x41_evaluation.metrics.per.CC_both.modes_SI.xlsx  Table SI 14
#   output/170_collinearity_jaccard/Pxx_SI_Table_Jaccard_strong_pairs.csv           Table SI 16
#   output/210_odds_ratios_figure_3/R20_q01_univariate.ORs_filtered_SI.xlsx         Table SI 18
#   input/500_si_tables/Table SI 20 - NTS Trottheide final.xlsx                     Table SI 20 (result of the manual
#                                                                                    evaluation of the NTS data)
#
# Output
#   output/500_si_tables/ChemOrigin_SI_tables.xlsx
#   (Table SI 6, the training compounds, is too large for Excel and is provided separately as
#   output/090_feature_matrix/x01_training.data.csv.gz; published on Zenodo, DOI: TODO)
#
# Run from the repository root (working directory = repository root).
# ==============================================================================

library(tidyverse)
library(readxl)
library(openxlsx)

in_dir  <- "input/500_si_tables"
out_dir <- "output/500_si_tables"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)


# ==============================================================================
# (1) Tables
# ==============================================================================
Table_SI_1 <- read_excel("output/040_canopus_evaluation/x27x_740.compounds.SI.xlsx", sheet = 1)

Table_SI_2 <- read_excel(file.path(in_dir, "Table SI 2 - Reference Standards.xlsx"), sheet = 1) %>%
  select(1:4)

Table_SI_13 <- read_excel("output/040_canopus_evaluation/x40a_CCs_xboth.ESI.modes_SI.xlsx", sheet = 1)

Table_SI_14 <- read_excel("output/040_canopus_evaluation/x41_evaluation.metrics.per.CC_both.modes_SI.xlsx", sheet = 1)

Table_SI_16 <- read.csv("output/170_collinearity_jaccard/Pxx_SI_Table_Jaccard_strong_pairs.csv",
                        sep = ",", dec = ".", header = TRUE)

Table_SI_18 <- read_excel("output/210_odds_ratios_figure_3/R20_q01_univariate.ORs_filtered_SI.xlsx", sheet = 1)

Table_SI_20 <- read_excel(
  file.path(in_dir, "Table SI 20 - NTS Trottheide final_NEW.xlsx"),
  sheet = 1
) %>%
  rename(`Anthropogenic probability (%)` = `Anthropogenic probability (%)b`) %>%
  mutate(
    # SIRIUS score rounded to whole percent; "-" (no SIRIUS score) is kept
    `SIRIUS Score (%)` = suppressWarnings(round(as.numeric(`SIRIUS Score (%)`), 0)),
    `SIRIUS Score (%)` = if_else(
      is.na(`SIRIUS Score (%)`),
      "-",
      as.character(`SIRIUS Score (%)`)
    ),
    # as text: compounds with several peaks have several values, e.g. "99; 98"
    `Anthropogenic probability (%)` = as.character(`Anthropogenic probability (%)`)
  ) %>%
  select(-`precursor ion`)

# ==============================================================================
# (2) Captions
# ==============================================================================
captions <- list(
  "Table_SI_1"  = "Table S1. Overview of 740 environmentally relevant compounds analyzed by LC-HRMS2, including information on CAS, InChiKey, use category and ESI ionization mode.",
  "Table_SI_2"  = "Table S2. Overview of 31 reference standards used for structure confirmation during non-target screening.",
  "Table_SI_13" = "Table S3. Overview of 740 environmentally relevant compounds, including information on compound classes annotated by SIRIUS on basis of LC-HRMS2 data and by ClassyFire on basis of InChIKeys.",
  "Table_SI_14" = "Table S14. Overview of accuracy, precision, recall, and MCC for 945 compound classes annotated to 740 reference standards detected in positive (ESI+) or negative (ESI-) ionization mode.",
  "Table_SI_16" = "Table S16. Overview of the 323 compound class (CC) pairs among the 1,747 CCs retained after feature selection with Jaccard similarity > 0.7, reflecting collinearity arising from the hierarchical ClassyFire taxonomy. Of these 1,747 CCs, 478 (27.4%) had at least one such strongly collinear partner.",    "Table_SI_18" = "Table SI 18. Univariate odds ratios (ORs) with 95% confidence intervals (CIs) and model-based ORs (not interpretable individually; section 4.2.5.4) for anthropogenic vs. natural origin of the 850 of 1,747 CCs retained after feature selection that occur in at least 0.1% of all 98,404 ACs and NCs in the training set (12,406 ACs, 85,998 NCs). The AC fraction gives the proportion of ACs among all compounds annotated with the respective CC. CCs absent from one origin class are marked accordingly. Their univariate ORs are finite only due to the Haldane-Anscombe correction and should not be interpreted as effect sizes. Effect categories (based on univariate ORs): diagnostic (CC absent from one origin class), strong (OR > 10 or < 0.1), weak to moderate (0.1 ≤ OR ≤ 10).",
  "Table_SI_20" = "Table S20. Final list of 123 unique compounds retained after multi-step filtering (13,761 → 133 candidate peaks). All were classified as ACs and assigned to one of the manually selected clusters in Figure 4 (main manuscript). Eight compounds were detected as multiple adduct peaks (marked *; Adduct, ID, and P(AC) listed for all peaks); one compound was annotated to two peaks at different retention times (**; both RTs listed). Sorted by Confirmation Level, ESI mode, Filter category. Confirmation Levels: Schymanski et al. (2014)."
)

tables <- list(
  "Table_SI_1"  = Table_S1,
  "Table_SI_2"  = Table_S2,
  "Table_SI_13" = Table_S13,
  "Table_SI_14" = Table_S14,
  "Table_SI_16" = Table_S16,
  "Table_SI_18" = Table_S18,
  "Table_SI_20" = Table_S20
)


# ==============================================================================
# (3) Workbook: one sheet per table, bold caption in row 1, table from row 3
# ==============================================================================
wb <- createWorkbook()

for (sheet_name in names(tables)) {
  addWorksheet(wb, sheet_name)
  writeData(wb, sheet_name, captions[[sheet_name]], startRow = 1, startCol = 1)
  addStyle(wb, sheet_name, style = createStyle(textDecoration = "bold"), rows = 1, cols = 1)
  writeData(wb, sheet_name, tables[[sheet_name]], startRow = 3, startCol = 1)
}

saveWorkbook(wb, file.path(out_dir, "ChemOrigin_SI_tables.xlsx"), overwrite = TRUE)
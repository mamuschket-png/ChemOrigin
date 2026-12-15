# ==============================================================================
# 050 Trottheide
#
# Non-target screening (NTS) of the Trottheide water samples (lake water,
# groundwater, reference sites; LC-HRMS, ESI+ and ESI-):
#   (1) compound classes (CCs) predicted by SIRIUS/CANOPUS
#   (2) peak table from MZmine: blank correction, replicates, sample names
#   (3) hierarchical clustering of samples and peaks (Figure 4) and assignment
#       of the peaks to the peak clusters
#   (4) combination of CCs, peak table and peak clusters; statistics on MS/MS
#       data and annotated CCs (basis of Table SI 19)
#   (5) completion of the CCs by their parent classes (ClassyFire taxonomy)
#   (6) sample name key: raw data files (mzML) -> sample labels in the publication
#
# Inputs
#   input/050_trottheide/SIRIUS_Summaries/...      SIRIUS 5.8.5 exports (6 files)
#   input/050_trottheide/231207_..._ESIpos_mz3.csv MZmine peak table ESI+
#   input/050_trottheide/231204_..._ESIneg_mz3.csv MZmine peak table ESI-
#   input/tax_nodes.json                           ClassyFire taxonomy
#
# Outputs (output/050_trottheide/)
#   x17_SIRIUS.summaries_filter_elements_MZmine_whole.taxonomic.tree.rds
#                                   input of 070_data_compilation.R
#   x12m_Heatmap_Fig4.png           Figure 4
#   x11c_Peak_Dendrogram_Cut.Tree_200.Clusters.png, ..._500.Clusters.png
#                                   peak dendrograms used to define the clusters
#   z02_SIRIUS.INFOS_SHORT.xlsx     basis of Table SI 19 (final table edited manually)
#   z02_SIRIUS.INFOS_SHORT2.xlsx, z03_SIRIUS.INFOS.xlsx
#                                   peaks per ionisation mode and per cluster
#   z11_sample_name_key.csv         mzML file names -> sample labels (Figure 4, Tables SI 10, SI 11)
#
# Run from the repository root (working directory = repository root).
# ==============================================================================

library(tidyverse)
# matrixStats (rowSds, rowMaxs) is called with matrixStats:: because its count() would mask dplyr::count()
library(gplots)        # heatmap.2()
library(jsonlite)      # fromJSON()

in_dir  <- "input/050_trottheide"
out_dir <- "output/050_trottheide"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)


# ==============================================================================
# (1) SIRIUS/CANOPUS: compound classes
# ==============================================================================
# One export per ionisation mode and mass range. Each row is a peak (MZmine ID),
# each further column the probability of one CC ("ClassyFire#..." or "NPC#...").
# Only peaks with an accepted adduct are used; CCs are kept if their
# probability is >= 0.8. NPC classes are not used.

# Adducts accepted for annotation (all others are removed)
accepted_adducts <- c(
  "[M + H]+", "[M + H3N + H]+", "[M - H2O + H]+", "[M - H4O2 + H]+", "[M + Na]+",   # ESIpos
  "[M - H]-", "[M - H2O - H]-"                                                      # ESIneg
)

# Minimum probability for a predicted CC (CANOPUS)
threshold <- 0.8

# Read one SIRIUS export and keep peaks with accepted adducts
read_sirius <- function(mode, Sirius_masses, file) {
  read_tsv(file.path(in_dir, "SIRIUS_Summaries", file), na = c(""), show_col_types = FALSE) %>%
    mutate(
      mode = mode,
      Sirius = "v5.8.5",
      Sirius_masses = Sirius_masses,
      # MZmine ID = number at the end of "id", e.g. "1_231207_..._ESIp_151" -> "151"
      ID = str_extract(id, "\\d{1,5}$")
    ) %>%
    select(-id, -name) %>%
    relocate(ID, adduct, molecularFormula, mode, Sirius, Sirius_masses) %>%
    filter(adduct %in% accepted_adducts)
}

# Read all six SIRIUS exports (one per ionization mode and mass range; SIRIUS was run separately for each)
x01_SIRIUS.summaries <- list(
  read_sirius(
    mode          = "ESIpos",
    Sirius_masses = "0-200",
    file          = "ESIpos/TopHits/0-200/predictions.tsv"
  ),
  read_sirius(
    mode          = "ESIpos",
    Sirius_masses = "200-250",
    file          = "ESIpos/TopHits/200-250/predictions.tsv"
  ),
  read_sirius(
    mode          = "ESIpos",
    Sirius_masses = "250-350",
    file          = "ESIpos/TopHits/250-350/predictions.tsv"
  ),
  read_sirius(
    mode          = "ESIpos",
    Sirius_masses = "350-850",
    file          = "ESIpos/TopHits/350-850/predictions.tsv"
  ),
  read_sirius(
    mode          = "ESIneg",
    Sirius_masses = "0-350",
    file          = "ESIneg/TopHits/0-350/predictions_neg.tsv"
  ),
  read_sirius(
    mode          = "ESIneg",
    Sirius_masses = "350-850",
    file          = "ESIneg/TopHits/350-850/predictions_neg.tsv"
  )
)

# Peaks with SIRIUS results = peaks with MS/MS spectrum (needed for the statistics in (4a))
x00_MSMS.info <- x01_SIRIUS.summaries %>%
  map(
    ~ distinct(.x, ID, mode)        # reduce each of the 6 tables to its peaks first (saves memory)
  ) %>%
  bind_rows() %>%                   # then combine the 6 small tables
  distinct() %>%                    # each peak only once
  mutate(
    MSMS.acquired = "yes",
    # unique peak name across both modes, e.g. "P151" (ESIpos) or "N151" (ESIneg)
    ID_mode       = paste0(
      if_else(mode == "ESIpos", "P", "N"),
      ID
    )
  ) %>%
  select(ID_mode, ID, mode, MSMS.acquired)


# Long format (one row per peak and CC), CCs with probability >= threshold
x01b_SIRIUS.summaries_filter <- x01_SIRIUS.summaries %>%
  map(~ .x %>%
        pivot_longer(
          -(ID:Sirius_masses),
          names_to = "Sirius_compound_class",
          values_to = "Sirius_probability"
        ) %>%
        mutate(Sirius_probability = as.double(Sirius_probability)) %>%
        filter(Sirius_probability >= threshold)
  ) %>%
  bind_rows() %>%
  separate(Sirius_compound_class, sep = "#", into = c("compound_class_category", "compound_class")) %>%
  mutate(compound_class_category = if_else(compound_class_category == "NPC", "NPC", "SIRIUS")) %>%
  filter(compound_class_category != "NPC")

rm(x01_SIRIUS.summaries)


# --- Elemental composition of the molecular formula (one column per element) ---
x03x_elemental_composition <- x01b_SIRIUS.summaries_filter %>%
  group_by(ID, mode) %>%
  summarise(
    precursorFormula = unique(molecularFormula)
    ) %>%
  ungroup() %>% 
  mutate(components = str_extract_all(precursorFormula, "[A-Z][a-z]?[0-9]*")) %>%
  unnest(components) %>%
  mutate(
    element  = str_extract(components, "[A-Z][a-z]?"),
    quantity = str_extract(components, "[0-9]+"),
    quantity = if_else(is.na(quantity), 1L, as.integer(quantity))
  ) %>%
  select(-components, -precursorFormula) %>%
  pivot_wider(names_from = element, values_from = quantity, values_fill = 0)

x03_SIRIUS.summaries_filter_elements <- x01b_SIRIUS.summaries_filter %>%
  left_join(
    x03x_elemental_composition, 
    by = c("ID", "mode")
    )

rm(x01b_SIRIUS.summaries_filter, x03x_elemental_composition)


# ==============================================================================
# (2) MZmine peak table
# ==============================================================================
x05x_MZmine_Output_ESIpos <- read.csv(
  file.path(in_dir, "231207_Trottheide-08+1123_SPE_MeOH_NT_ddMS2-ESIpos_mz3.csv"),
  sep = ";", dec = ".", header = TRUE, na.strings = c("")
)

x05x_MZmine_Output_ESIneg <- read.csv(
  file.path(in_dir, "231204_Trottheide-08+1123_SPE_MeOH_NT_ddMS2-ESIneg_mz3.csv"),
  sep = ";", dec = ".", header = TRUE, na.strings = c("")
)

# --- MZmine annotations per peak (retention time, m/z, target list, library search, adduct groups) ---
x05x_MZmine_Annotations <- bind_rows(
  x05x_MZmine_Output_ESIpos %>% mutate(mode_MZmine = "ESIpos"),
  x05x_MZmine_Output_ESIneg %>% mutate(mode_MZmine = "ESIneg")
) %>%
  select(
    ID = id,
    rt,
    mz,
    mode_MZmine,
    MZMine_compound_db_identity.compound_name = compound_db_identity.compound_name,
    MZMine_compound_db_identity.compound_annotation_score = compound_db_identity.compound_annotation_score,
    MZMine_spectral_db_matches.compound_name = spectral_db_matches.compound_name,
    MZMine_spectral_db_matches.cosine_score = spectral_db_matches.cosine_score,
    MZMine_adducts_group = feature_group   # adducts of the same compound share one group
  )


# ------------------------------------------------------------------------------
# (2a) Blank correction (code by Martin Krauss, slightly adapted)
# ------------------------------------------------------------------------------
refined_pos <- x05x_MZmine_Output_ESIpos %>%
  rename_with(~ str_remove(., "datafile.231207.")) %>%
  select(id, rt, mz, ends_with(".height")) %>%
  rename_with(~ str_remove(., ".mzML.height"))

refined_neg <- x05x_MZmine_Output_ESIneg %>%
  rename_with(~ str_remove(., "datafile.231204.")) %>%
  select(id, rt, mz, ends_with(".height")) %>%
  rename_with(~ str_remove(., ".mzML.height"))

# Unique peak ID across both modes
refined_pos$id <- sub("^", "P", refined_pos$id)
refined_neg$id <- sub("^", "N", refined_neg$id)

# The ESI- table contains one additional blank run; it is removed to combine both modes
refined_neg <- refined_neg %>% select(-setdiff(names(refined_neg), names(refined_pos)))
refined <- rbind(refined_pos, refined_neg)

# Split into blanks and samples (calibration and QC runs are not used)
id <- as.data.frame(refined$id)
colnames(id) <- "id"

refined_blank <- select(refined, contains("Blank"))
refined_blank <- cbind(id, refined_blank)
rownames(refined_blank) <- refined_blank$id
refined_blank <- refined_blank[, -1]

refined_samples <- select(refined, -contains(c("Cal", "QC", "Blank")))
refined_samples <- refined_samples[, 4:ncol(refined_samples)]   # without id, rt, mz
refined_samples <- cbind(id, refined_samples)
rownames(refined_samples) <- refined_samples$id
refined_samples <- refined_samples[, -1]
refined_samples <- refined_samples %>% replace(is.na(.), 0)

# Blank threshold per peak: mean + t(0.95, n - 1) * sd of the blanks (17 blank runs);
# 0 if the peak occurs in fewer than 3 blanks
refined_blank$mean <- rowMeans(refined_blank, na.rm = TRUE)
refined_blank$sd <- matrixStats::rowSds(as.matrix(refined_blank, na.rm = TRUE))
refined_blank$count <- rowSums(!is.na(refined_blank[, 1:17]))
refined_blank$mean <- refined_blank$mean %>% replace(is.na(.), 0)
refined_blank$sd <- refined_blank$sd %>% replace(is.na(.), 0)

refined_blank <- refined_blank %>%
  mutate(
    blank_features_threshold = case_when(
      count < 3  ~ 0,
      count >= 3 ~ (refined_blank$mean + stats::qt(p = 0.95, df = refined_blank$count - 1) * refined_blank$sd)
    )
  )
refined_blank$blank_features_threshold <- refined_blank$blank_features_threshold %>% replace(is.na(.), 0)

blank_features_threshold <- refined_blank$blank_features_threshold

# Blank correction: set all intensities below the blank threshold of the feature (row) to 0
refined_samples.bc <- refined_samples
refined_samples.bc[refined_samples.bc < blank_features_threshold] <- 0

rs.bc <- refined_samples.bc[which(rowSums(refined_samples.bc) != 0), ] %>%
  rownames_to_column("id") %>%
  as_tibble()

# Remove the run number at the beginning of the sample names
colnames(rs.bc) <- sub("^\\d+_", "", colnames(rs.bc))

# Split the peak ID into mode and MZmine ID, add the MZmine annotations
x05x_MZmine_Output_ESIposneg_blank.corrected <- rs.bc %>%
  extract(col = id, into = c("mode_MZmine", "ID"), regex = "([PN])([0-9]+)") %>%
  mutate(
    mode_MZmine = case_when(
      mode_MZmine == "P" ~ "ESIpos",
      mode_MZmine == "N" ~ "ESIneg"
    ),
    ID = as.double(ID)
  ) %>%
  left_join(x05x_MZmine_Annotations, by = c("ID", "mode_MZmine")) %>%
  select(ID, mode_MZmine, rt, mz, MZMine_compound_db_identity.compound_name : MZMine_adducts_group, everything())

rm(x05x_MZmine_Output_ESIpos, x05x_MZmine_Output_ESIneg, x05x_MZmine_Annotations,
   refined, refined_pos, refined_neg, refined_blank, refined_samples, refined_samples.bc,
   rs.bc, id, blank_features_threshold)


# ------------------------------------------------------------------------------
# (2b) Mean of replicates; stagnant samples removed
# ------------------------------------------------------------------------------
x06x_MZmine_Output_ESIposneg_blank.corrected_CleanedSamples <- x05x_MZmine_Output_ESIposneg_blank.corrected %>%
  rename(
    GWM_2.2007_OP_rep1_230830   = GWM_2.2007_OP_230830.rep1,
    GWM_2.2007_OP_rep2_230830   = GWM_2.2007_OP_230830.rep2,
    GWM_2.2007_OP_rep3_230830   = GWM_2.2007_OP_230830.rep3,
    Tornowfliess_ds_rep1_230829 = Tornowfliess_ds_230829_rep1,
    Tornowfliess_ds_rep2_230829 = Tornowfliess_ds_230829_rep2,
    Tornowfliess_ds_rep3_230829 = Tornowfliess_ds_230829_rep3
  ) %>%
  
  # Triplicates at two sites
  mutate(
    GWM_2.2007_OP_230830_mean.replicates = (GWM_2.2007_OP_rep1_230830 + GWM_2.2007_OP_rep2_230830 + GWM_2.2007_OP_rep3_230830) / 3,
    Tornowfliess_ds_230829_mean.replicates = (Tornowfliess_ds_rep1_230829 + Tornowfliess_ds_rep2_230829 + Tornowfliess_ds_rep3_230829) / 3
  ) %>%
  relocate(GWM_2.2007_OP_230830_mean.replicates, .after = Tornowfliess_ups_231113) %>%
  relocate(Tornowfliess_ds_230829_mean.replicates, .after = GWM_2.2007_OP_230830_mean.replicates) %>%
  
  select(
    -GWM_2.2007_OP_rep1_230830, -GWM_2.2007_OP_rep2_230830, -GWM_2.2007_OP_rep3_230830,
    -Tornowfliess_ds_rep1_230829, -Tornowfliess_ds_rep2_230829, -Tornowfliess_ds_rep3_230829,
    # Stagnant samples: peaks found only there are removed below, all other peaks are kept
    -GWM_1.2023_OP_stagnant_1oben_231113,
    -GWM_1.2023_OP_stagnant_2unten_231113
  ) %>%
  
  # Remove peaks that occurred only in the stagnant samples
  mutate(
    sum_all.intensities.all.samples = rowSums(
      select(., GWM_4.2006_MP_230830 : Tornowfliess_ds_230829_mean.replicates),
      na.rm = TRUE
    )
  ) %>%
  filter(sum_all.intensities.all.samples > 0) %>%
  select(-sum_all.intensities.all.samples) %>%
  
  # Unique peak ID across both modes, e.g. "P151", "N151"
  mutate(
    dummi_mode = case_when(
      mode_MZmine == "ESIpos" ~ "P",
      mode_MZmine == "ESIneg" ~ "N"
    ),
    ID = as.character(ID)
  ) %>%
  unite(dummi_mode, ID, col = ID_mode, sep = "", remove = FALSE) %>%
  select(-dummi_mode)

rm(x05x_MZmine_Output_ESIposneg_blank.corrected)


# ------------------------------------------------------------------------------
# (2c) Sample names
# ------------------------------------------------------------------------------
# Original run names -> intermediate names (renamed again for Figure 4 in (3b));
# also used for the sample name key in (6)
clean_sample_name <- function(x) {
  x <- str_remove(x, "(_|\\.)?(mean.replicates|.rep1)$")
  x <- str_replace_all(x, "(^|_|\\.)oben($|_|\\.)", "\\1Top\\2")
  x <- str_replace_all(x, "(^|_|\\.)unten($|_|\\.)", "\\1Bottom\\2")
  
  # Filter layer of groundwater wells: OP -> UL (upper), MP -> ML (middle), UP -> LL (lower layer)
  x <- str_replace(x, "OP", "UL")
  x <- str_replace(x, "MP", "ML")
  x <- str_replace(x, "UP", "LL")
  
  x <- str_replace(x, "_AL_", "_")
  
  x <- str_replace(x, "_Westbecken_", "_West.basin_")
  x <- str_replace(x, "_Nordbecken_", "_Nord.basin_")
  x <- str_replace(x, "_Ostbecken_", "_East.basin_")
  
  # Sampling campaigns
  x <- str_replace(x, "230829", "Aug.2023")
  x <- str_replace(x, "230830", "Aug.2023")
  x <- str_replace(x, "231114", "Nov.2023")
  x <- str_replace(x, "231113", "Nov.2023")
  
  x <- if_else(x == "Havel_Trottheidestich_Aug.2023", "Havel_Aug.2023", x)
  
  x <- str_replace_all(x, "(^|_|\\.)ups($|_|\\.)", "\\1upstream\\2")
  x <- str_replace_all(x, "(^|_|\\.)ds($|_|\\.)", "\\1downstream\\2")
  x <- str_replace_all(x, "(^|_|\\.)Gr($|_|\\.)", "\\1Grosser\\2")
  x
}


# Table of original sample names and their cleaned names (one row per sample)
z10_Probenuebersicht_long <- x06x_MZmine_Output_ESIposneg_blank.corrected_CleanedSamples[1, ] %>%
  select(GWM_4.2006_MP_230830 : Tornowfliess_ds_230829_mean.replicates) %>%
  pivot_longer(
    GWM_4.2006_MP_230830 : Tornowfliess_ds_230829_mean.replicates,
    names_to = "sample_name",
    values_to = "egal"
  ) %>%
  select(-egal) %>%
  mutate(cleaned_name = clean_sample_name(sample_name))

x06x_MZmine_Output_ESIposneg_blank.corrected_CleanedSamples.and.Names <- x06x_MZmine_Output_ESIposneg_blank.corrected_CleanedSamples %>%
  pivot_longer(
    GWM_4.2006_MP_230830 : Tornowfliess_ds_230829_mean.replicates,
    names_to = "sample_name_OLD",
    values_to = "Intensity"
  ) %>%
  left_join(z10_Probenuebersicht_long, by = c("sample_name_OLD" = "sample_name")) %>%
  select(-sample_name_OLD) %>%
  rename(sample_name = cleaned_name) %>%
  pivot_wider(names_from = sample_name, values_from = Intensity)

rm(x06x_MZmine_Output_ESIposneg_blank.corrected_CleanedSamples)


# ==============================================================================
# (3) Hierarchical clustering of samples and peaks
# ==============================================================================

# ------------------------------------------------------------------------------
# (3a) Peaks used for clustering (code by Martin Krauss)
# ------------------------------------------------------------------------------
x07_Proben.zum.Clustern <- x06x_MZmine_Output_ESIposneg_blank.corrected_CleanedSamples.and.Names %>%
  select(-(ID : MZMine_adducts_group)) %>%    # ID_mode + 51 samples
  mutate_all(~ replace(., . == 0, NA))

x07_Proben.zum.Clustern$count  <- rowSums(!is.na(x07_Proben.zum.Clustern[, 2:52]))
x07_Proben.zum.Clustern$maXint <- matrixStats::rowMaxs(as.matrix(x07_Proben.zum.Clustern[, 2:52]), na.rm = TRUE)

# Peaks with max. intensity > 1E6, detected in at least 15 of 51 samples
threshold_intensity <- 1E6
threshold_count <- 14

x08b_Proben.zum.Clustern_I.and.count.Threshold <- x07_Proben.zum.Clustern %>%
  filter(maXint > threshold_intensity) %>%
  filter(count > threshold_count)

# log10 intensities, non-detects = 0
x09_Proben.zum.Clustern_Threshold_ohne.IDs <- as.data.frame(x08b_Proben.zum.Clustern_I.and.count.Threshold[, 2:52])
x09_Proben.zum.Clustern_Threshold_ohne.IDs[x09_Proben.zum.Clustern_Threshold_ohne.IDs == 0] <- NA
x09_Proben.zum.Clustern_Threshold_ohne.IDs_LOG <- log10(x09_Proben.zum.Clustern_Threshold_ohne.IDs)
x09_Proben.zum.Clustern_Threshold_ohne.IDs_LOG[is.na(x09_Proben.zum.Clustern_Threshold_ohne.IDs_LOG)] <- 0

rm(x07_Proben.zum.Clustern, x09_Proben.zum.Clustern_Threshold_ohne.IDs)


# ------------------------------------------------------------------------------
# (3b) Figure 4: sample renaming and heatmap
# ------------------------------------------------------------------------------
# Naming scheme of samples: <type> <site> <campaign> (labels follow Tables SI 10 and SI 11)
#   e.g. "SWM.2_East.basin_Top_Nov.2023"     -> "LW2 E-top Nov"
#        "GWM_2.2006_UL_Aug.2023"            -> "GW 2-2006 UL Aug"
#        "Grosser_Burgwaller_Stich_Nov.2023" -> "REF Grosser Burgwaller Stich Nov"
#
# Groundwater groups are not part of the label; they are shown only in the colour bar:
#   LW               lake water (Trottheidestich; Table SI 10)
#   GWA1-out         Aquifer 1, lake outflow (N/NE)
#   GWA1-in          Aquifer 1, lake inflow (SW/W)
#   GWA1-indifferent Aquifer 1, indifferent flow relation to the lake (Table SI 11)
#   GWA2             Aquifer 2 (connection to the lake unclear)
#   REF              reference sites at adjacent lakes and rivers
# Site: lake: monitoring point + basin (E/W/N) + depth (top/bottom);
#       groundwater: well ID + filter layer (UL = upper, ML = middle, LL = lower layer)
# Campaign: Aug / Nov (all samples taken in 2023, so the year is dropped)

# x12a: Original sample names
x12a_Probennamen.alt <- names(x09_Proben.zum.Clustern_Threshold_ohne.IDs_LOG)

# x12b: Assignment of groundwater wells to aquifer / flow zone (Table SI 11)
# Key = well ID + filter layer as it appears in the sample name (without "GWM_" and campaign)
x12b_GW.Zuordnung <- tribble(
  ~well,          ~group,
  # Aquifer 1 - downstream of the lake (N/NE)
  "2.2006_UL",    "GWA1-out",
  "3.2006_UL",    "GWA1-out",
  "1.2007_UL",    "GWA1-out",
  "1.2023_UL",    "GWA1-out",
  "4.2006_UL2",   "GWA1-out",
  # Aquifer 1 - upstream of the lake (SW/W)
  "6.2006_UL",    "GWA1-in",
  "7.2006_UL",    "GWA1-in",
  # Aquifer 1 - indifferent flow relation to the lake
  "1.2006_UL",    "GWA1-indifferent",
  "5.2006_UL2",   "GWA1-indifferent",
  "2.2007_UL",    "GWA1-indifferent",
  # Aquifer 2 - below the lake, flow NNW -> S; one group, as its connection to the lake is unclear
  "1.2006_ML",    "GWA2",
  "2.2006_ML",    "GWA2",
  "3.2006_ML",    "GWA2",
  "4.2006_ML",    "GWA2",
  "5.2006_ML",    "GWA2",
  "6.2006_ML",    "GWA2",
  "6.2006_LL",    "GWA2",
  "7.2006_ML",    "GWA2",
  "7.2006_LL",    "GWA2"
)

# x12c: Abbreviations of the lake basins
x12c_Becken.Abk <- tribble(
  ~lw_basin_full, ~lw_basin,
  "East",         "E",
  "West",         "W",
  "Nord",         "N"
)

# x12d: Old -> new sample names incl. group and campaign
x12d_Probennamen.Mapping <- tibble(old = x12a_Probennamen.alt) %>%
  mutate(
    campaign = str_extract(old, "(Aug|Nov)(?=\\.2023$)"),
    base     = str_remove(old, "_(Aug|Nov)\\.2023$"),
    
    type     = case_when(
      str_starts(base, "SWM") ~ "LW",
      str_starts(base, "GWM") ~ "GW",
      TRUE                    ~ "REF"
      ),
    
    # Groundwater: well ID + filter layer (join key for x12b)
    well     = if_else(
      type == "GW", 
      str_remove(base, "^GWM_"), 
      NA_character_
      ),
    
    # Lake water: monitoring point, basin, depth
    lw_num        = str_extract(base, "(?<=^SWM\\.)\\d"),
    lw_basin_full = str_extract(base, "(?<=_)(East|West|Nord)(?=\\.basin_)"),
    lw_depth      = str_to_lower(str_extract(base, "(?<=_)(Top|Bottom)$"))
  ) %>%
  left_join(
    x12c_Becken.Abk, 
    by = "lw_basin_full"
    ) %>%
  left_join(
    x12b_GW.Zuordnung, 
    by = "well"
    ) %>%
  mutate(
    site = case_when(
      type == "LW"  ~ paste0("LW", lw_num, " ", lw_basin, "-", lw_depth),
      type == "GW"  ~ paste("GW",
                            well %>%
                              str_replace("\\.", "-") %>%   # 7.2006 -> 7-2006 (as in Table SI 11)
                              str_replace("_", " ")),
      type == "REF" ~ paste("REF", str_replace_all(base, "_", " "))
    ),
    new   = paste(site, campaign),
    group = coalesce(group, type)
  )

stopifnot(
  x12d_Probennamen.Mapping %>% filter(is.na(campaign)) %>% nrow() == 0,             # campaign recognised
  x12d_Probennamen.Mapping %>% filter(type == "GW", group == "GW") %>% nrow() == 0, # every well has a group
  x12d_Probennamen.Mapping %>% dplyr::count(new) %>% filter(n > 1) %>% nrow() == 0          # labels unique
)

# x12e: Log intensities with new sample names
x12e_Proben.zum.Clustern_Threshold_ohne.IDs_LOG_neue.Namen <-
  x09_Proben.zum.Clustern_Threshold_ohne.IDs_LOG %>%
  rename(all_of(deframe(select(x12d_Probennamen.Mapping, new, old))))

# x12f: Group and campaign per sample; factor levels from lake-affected to unaffected
x12f_Heatmap.Annotation <- x12d_Probennamen.Mapping %>%
  transmute(
    sample   = new,
    Group    = factor(group, levels = c("LW", "GWA1-out", "GWA1-indifferent", "GWA1-in", "GWA2", "REF")),
    Campaign = campaign
  )

# x12g: Matrix with samples in rows and peaks in columns
x12g_Proben.zum.Clustern_Threshold_ohne.IDs_LOG_MATRIX <-
  x12e_Proben.zum.Clustern_Threshold_ohne.IDs_LOG_neue.Namen %>%
  as.matrix() %>%
  t()

# x12h, x12i: Clustering of samples (Manhattan distance on log intensities, complete linkage)
x12h_Distanzmatrix <- dist(x12g_Proben.zum.Clustern_Threshold_ohne.IDs_LOG_MATRIX, method = "manhattan")
x12i_Proben.Cluster <- hclust(x12h_Distanzmatrix, method = "complete")

# x12j: Colour scale. heatmap.2 clamps values outside the breaks after clustering,
# so clustering is not affected: non-detects (0) -> white
x12j_Skala.von <- 4     # lowest detected log10 intensity shown in colour
x12j_Skala.bis <- 9     # upper end of colour key

# Every detected value must lie above the lower limit (otherwise shown in white like non-detects)
x12j_Min.Detektiert <- x12e_Proben.zum.Clustern_Threshold_ohne.IDs_LOG_neue.Namen %>%
  pivot_longer(everything(), values_to = "log_int") %>%
  filter(log_int > 0) %>%
  summarise(min = min(log_int)) %>%
  pull(min)
stopifnot(x12j_Min.Detektiert > x12j_Skala.von)

# First (narrow) bin = non-detects, 15 bins = detected range
x12j_Heatmap.Breaks <- c(x12j_Skala.von - 0.5, seq(x12j_Skala.von, x12j_Skala.bis, length.out = 16))
x12j_Heatmap.Farbskala <- c(
  "white",
  colorRampPalette(c("#FDD49E", "#FC8D59", "#D7301F", "#7F0000"))(15)
)

# x12k: Colour per sample group (row order = legend order)
x12k_Gruppen.Farben <- tribble(
  ~Group,             ~colour,
  "LW",               "#08519C",   # dark blue
  "GWA1-out",         "#6BAED6",   # light blue
  "GWA1-indifferent", "#D9D9D9",   # light grey
  "GWA1-in",          "#A6A6A6",   # mid grey
  "GWA2",             "#636363",   # dark grey
  "REF",              "#000000"    # black
)

# x12l: Colour per matrix row (sample)
x12l_Zeilen.Farben <-
  tibble(sample = rownames(x12g_Proben.zum.Clustern_Threshold_ohne.IDs_LOG_MATRIX)) %>%
  left_join(x12f_Heatmap.Annotation, by = "sample") %>%
  mutate(Group = as.character(Group)) %>%
  left_join(x12k_Gruppen.Farben, by = "Group") %>%
  pull(colour)
stopifnot(!anyNA(x12l_Zeilen.Farben))

# x12m: Heatmap with sample dendrogram and group colour bar
png(file.path(out_dir, "x12m_Heatmap_Fig4.png"),
    width = 12, height = 8, units = "in", res = 600, pointsize = 10)

x12m_Heatmap <- heatmap.2(
  x12g_Proben.zum.Clustern_Threshold_ohne.IDs_LOG_MATRIX,
  
  # Samples: clustering above; peaks: heatmap.2 default (Euclidean distance, complete linkage).
  # The peak dendrogram is used in (3c) to assign peaks to clusters.
  Rowv = as.dendrogram(x12i_Proben.Cluster),
  RowSideColors = x12l_Zeilen.Farben,
  
  col          = x12j_Heatmap.Farbskala,
  breaks       = x12j_Heatmap.Breaks,
  trace        = "none",
  sepcolor     = "black",
  density.info = "none",
  key.title    = NA,
  key.xlab     = expression(log[10]~"intensity"),
  key.par      = list(cex.lab = 1.5),
  xlab         = "",
  ylab         = "",
  na.rm        = TRUE,
  margins      = c(2, 14),
  
  # Layout with the group colour bar to the right of the sample labels:
  # 1 = RowSideColors, 2 = heatmap, 3 = row dendrogram, 4 = column dendrogram, 5 = colour key
  lmat         = rbind(c(5, 4, 0),
                       c(3, 2, 1)),
  lhei         = c(1, 7),
  lwid         = c(1, 6, 0.15),
  cexRow       = 1,
  labCol       = NA,
  offsetRow    = -0.2
)

# Legend in the lower right corner of the heatmap (device coordinates)
par(xpd = NA)
legend(
  x       = grconvertX(0.845, "ndc"),
  y       = grconvertY(0.03, "ndc"),
  xjust   = 1, yjust = 0,
  legend  = pull(x12k_Gruppen.Farben, Group),
  fill    = pull(x12k_Gruppen.Farben, colour),
  border  = "black",
  bg      = "white",
  box.col = "black",
  cex     = 1.1
)

dev.off()


# ------------------------------------------------------------------------------
# (3c) Peak clusters
# ------------------------------------------------------------------------------
# The peak dendrogram is cut into 200 and into 500 clusters. Clusters are numbered
# from left to right as displayed in the heatmap. The cluster groups were defined by
# visual inspection of the heatmap and the dendrograms (cluster numbers below).
x13a_col_hc <- as.hclust(x12m_Heatmap$colDendrogram)

# --- Dendrograms with cluster numbers ---
png(file.path(out_dir, "x11c_Peak_Dendrogram_Cut.Tree_200.Clusters.png"),
    width = 12, height = 4, units = "in", res = 600, pointsize = 10)
plot(x13a_col_hc, main = "Peak Dendrogram", labels = FALSE)
rh <- rect.hclust(x13a_col_hc, k = 200, border = "red")
text(x = head(cumsum(c(1, lengths(rh))), -1),
     y = weighted.mean(rev(x13a_col_hc$height)[2:3], c(4, 1)),
     labels = 1:200, col = "black", font = 2, cex = 0.3, srt = 90)
dev.off()

png(file.path(out_dir, "x11c_Peak_Dendrogram_Cut.Tree_500.Clusters.png"),
    width = 12, height = 4, units = "in", res = 600, pointsize = 10)
plot(x13a_col_hc, main = "Peak Dendrogram", labels = FALSE)
rh <- rect.hclust(x13a_col_hc, k = 500, border = "red")
text(x = head(cumsum(c(1, lengths(rh))), -1),
     y = weighted.mean(rev(x13a_col_hc$height)[2:3], c(4, 1)),
     labels = 1:500, col = "black", font = 2, cex = 0.3, srt = 90)
dev.off()

# --- Cluster number and cluster group per peak ---
x13f_Dataset_Clustered_FINAL <- tibble(
  ID_mode     = x08b_Proben.zum.Clustern_I.and.count.Threshold$ID_mode,
  cluster_200 = cutree(x13a_col_hc, k = 200),
  cluster_500 = cutree(x13a_col_hc, k = 500)
) %>%
  slice(x12m_Heatmap$colInd) %>%   # order of peaks as displayed in the heatmap
  
  # Number clusters from left to right in the order of appearance
  mutate(
    cluster.number_200.clusters = match(cluster_200, unique(cluster_200)),
    cluster.number              = match(cluster_500, unique(cluster_500))
  ) %>%
  group_by(cluster.number) %>%
  mutate(n.IDs_per.cluster = n_distinct(ID_mode)) %>%
  ungroup() %>%
  
  # Cluster groups: from the 200 clusters, otherwise from the 500 clusters
  mutate(
    cluster_von = case_when(
      cluster.number_200.clusters >= 29  & cluster.number_200.clusters <= 48  ~ "Unspecific",
      cluster.number_200.clusters >= 87  & cluster.number_200.clusters <= 99  ~ "LW & Effluent GWA 1",
      cluster.number_200.clusters >= 100 & cluster.number_200.clusters <= 101 ~ "LW & Effluent GWA 1 & RW (1)",
      cluster.number >= 493 & cluster.number <= 497 ~ "LW",
      cluster.number >= 498 & cluster.number <= 499 ~ "LW & Effluent GWA 1 & RW (2)",
      cluster.number == 500                         ~ "LW & RW",
      TRUE ~ "IDs zum Clustern genutzt aber keinem Cluster zugeordnet"
    )
  ) %>%
  select(ID_mode, cluster.number, n.IDs_per.cluster, cluster_von)

print(dplyr::count(x13f_Dataset_Clustered_FINAL, cluster_von))


# ==============================================================================
# (4) Combination of SIRIUS results, peak table and peak clusters
# ==============================================================================
x14_SIRIUS.summaries_filter_elements_MZmine_pre <- x06x_MZmine_Output_ESIposneg_blank.corrected_CleanedSamples.and.Names %>%
  left_join(
    x03_SIRIUS.summaries_filter_elements, 
    by = c("ID", "mode_MZmine" = "mode")
    ) %>%
  rename(mode = mode_MZmine) %>%
  left_join(
    x13f_Dataset_Clustered_FINAL, 
    by = "ID_mode"
    ) %>%
  
  select(
    ID_mode, 
    ID, 
    mode, 
    rt, 
    mz, 
    adduct,
    cluster.number, 
    n.IDs_per.cluster, 
    cluster_von,
    molecularFormula : Br,
    MZMine_compound_db_identity.compound_name : Tornowfliess_downstream_Aug.2023
  ) %>%
  
  # Remove peaks without intensity in the Trottheide samples: peaks removed by the blank
  # correction, and peaks detected only in calibration runs (reference standards)
  mutate(sum = rowSums(across(GWM_4.2006_ML_Aug.2023 : Tornowfliess_downstream_Aug.2023))) %>%
  filter(sum != 0) %>%
  select(-sum) %>%
  
  mutate(
    NonTarget.Peak.Mit.SIRIUS.Infos.FRAGE = if_else(is.na(Sirius), "nein!", "ja"),   # peak with annotated CC?
    cluster_von = if_else(is.na(cluster_von), "IDs nicht zum Clustern genutzt", cluster_von)
  )


# ------------------------------------------------------------------------------
# (4a) Statistics: peaks with MS/MS spectrum and with annotated CCs 
# (basis of Table SI 19; final table edited manually)
# ------------------------------------------------------------------------------
z02_SIRIUS.INFOS_pre <- x14_SIRIUS.summaries_filter_elements_MZmine_pre %>%
  mutate(n.CCs_TOTAL = n()) %>%
  group_by(ID_mode) %>%
  summarize(
    NTS.Peak.Mit.annotierter.CC = unique(NonTarget.Peak.Mit.SIRIUS.Infos.FRAGE),
    n.CCs_TOTAL = unique(n.CCs_TOTAL),
    cluster_von = unique(cluster_von)
  ) %>%
  ungroup()

z02_SIRIUS.INFOS <- z02_SIRIUS.INFOS_pre %>%
  left_join(x00_MSMS.info, by = "ID_mode") %>%
  mutate(
    n_Peaks.whole.inventory = n_distinct(ID_mode),
    MSMS.acquired = if_else(is.na(MSMS.acquired), "no", MSMS.acquired),
    
    n_Peaks.with.MSMS = sum(MSMS.acquired == "yes"),
    n_Peaks.with.annotated.CCs = sum(NTS.Peak.Mit.annotierter.CC == "ja"),
    n_Peaks.whole.inventory_with.MSMS_perc = round(n_Peaks.with.MSMS * 100 / n_Peaks.whole.inventory, 1),
    n_Peaks.with.CCs_perc = round(n_Peaks.with.annotated.CCs * 100 / n_Peaks.whole.inventory, 1),
    
    n.Peaks_clustered = sum(cluster_von != "IDs nicht zum Clustern genutzt"),
    n.Peaks_assigned.to.cluster = sum(
      cluster_von != "IDs nicht zum Clustern genutzt" &
        cluster_von != "IDs zum Clustern genutzt aber keinem Cluster zugeordnet"
    ),
    n.Peaks_assigned.to.cluster.with.MSMS = sum(
      cluster_von != "IDs nicht zum Clustern genutzt" &
        cluster_von != "IDs zum Clustern genutzt aber keinem Cluster zugeordnet" &
        MSMS.acquired == "yes"
    ),
    n.Peaks_assigned.to.cluster.with.CC = sum(
      cluster_von != "IDs nicht zum Clustern genutzt" &
        cluster_von != "IDs zum Clustern genutzt aber keinem Cluster zugeordnet" &
        NTS.Peak.Mit.annotierter.CC == "ja"
    ),
    n.Peaks_assigned.to.cluster.with.MSMS_perc = round(n.Peaks_assigned.to.cluster.with.MSMS * 100 / n.Peaks_assigned.to.cluster, 1),
    n.Peaks_assigned.to.cluster.with.CC_perc = round(n.Peaks_assigned.to.cluster.with.CC * 100 / n.Peaks_assigned.to.cluster, 1),
    
    n.Peaks_clustered.with.MSMS = sum(cluster_von != "IDs nicht zum Clustern genutzt" & MSMS.acquired == "yes"),
    n.Peaks_clustered.with.CCs = sum(cluster_von != "IDs nicht zum Clustern genutzt" & NTS.Peak.Mit.annotierter.CC == "ja"),
    n.Peaks_clustered.with.MSMS_perc = round(n.Peaks_clustered.with.MSMS * 100 / n.Peaks_clustered, 1),
    n.Peaks_clustered.with.CCs_perc = round(n.Peaks_clustered.with.CCs * 100 / n.Peaks_clustered, 1)
  ) %>%
  mutate(
    mode_ = case_when(
      str_starts(ID_mode, "N") ~ "ESIneg",
      str_starts(ID_mode, "P") ~ "ESIpos"
    )
  ) %>%
  group_by(mode_) %>%
  mutate(n_per.mode = n()) %>%
  ungroup()


z02_SIRIUS.INFOS_SHORT <- z02_SIRIUS.INFOS %>%
  select(-(ID_mode : MSMS.acquired), -mode_, -n_per.mode) %>%
  slice(1) %>%
  pivot_longer(1 : last_col(), names_to = "was", values_to = "wert")

openxlsx::write.xlsx(z02_SIRIUS.INFOS_SHORT, file.path(out_dir, "z02_SIRIUS.INFOS_SHORT.xlsx"))

# Number of peaks per ionisation mode
z02_SIRIUS.INFOS_SHORT2 <- z02_SIRIUS.INFOS %>%
  group_by(mode_) %>%
  summarize(n_per.mode = unique(n_per.mode)) %>%
  ungroup()

openxlsx::write.xlsx(z02_SIRIUS.INFOS_SHORT2, file.path(out_dir, "z02_SIRIUS.INFOS_SHORT2.xlsx"))

# Peaks with MS/MS spectrum and with annotated CCs per cluster group
z03_SIRIUS.INFOS <- z02_SIRIUS.INFOS %>%
  group_by(cluster_von) %>%
  summarise(
    n.Peaks_assigned.to.that.cluster = n(),
    n.Peaks_assigned.to.that.cluster.with.MSMS = sum(MSMS.acquired == "yes"),
    n.Peaks_assigned.to.that.cluster.with.CC = sum(NTS.Peak.Mit.annotierter.CC == "ja")
  ) %>%
  ungroup() %>%
  mutate(
    cluster.number = case_when(
      cluster_von == "Unspecific" ~ 1,
      cluster_von == "LW & Effluent GWA 1" ~ 2,
      cluster_von == "LW & Effluent GWA 1 & RW (1)" ~ 3,
      cluster_von == "LW & Effluent GWA 1 & RW (2)" ~ 3,
      cluster_von == "LW" ~ 4,
      cluster_von == "LW & RW" ~ 5
    ),
    xxx = "---",
    n.Peaks_assigned.to.that.cluster.with.MSMS_perc = round(n.Peaks_assigned.to.that.cluster.with.MSMS * 100 / n.Peaks_assigned.to.that.cluster, 1),
    n.Peaks_assigned.to.that.cluster.with.CC_perc = round(n.Peaks_assigned.to.that.cluster.with.CC * 100 / n.Peaks_assigned.to.that.cluster, 1)
  ) %>%
  relocate(cluster.number) %>%
  arrange(cluster.number)

openxlsx::write.xlsx(z03_SIRIUS.INFOS, file.path(out_dir, "z03_SIRIUS.INFOS.xlsx"))


# ------------------------------------------------------------------------------
# (4b) Peaks with annotated CCs only
# ------------------------------------------------------------------------------
x14_SIRIUS.summaries_filter_elements_MZmine <- x14_SIRIUS.summaries_filter_elements_MZmine_pre %>%
  select(-NonTarget.Peak.Mit.SIRIUS.Infos.FRAGE) %>%
  filter(!is.na(compound_class_category))

rm(x14_SIRIUS.summaries_filter_elements_MZmine_pre)


# ==============================================================================
# (5) Completion of the CCs by their parent classes (ClassyFire taxonomy)
# ==============================================================================
# SIRIUS does not always report all parent classes of a predicted CC. Missing
# parent classes are added from the ClassyFire taxonomy (up to 9 levels).

# --- Taxonomy: CC and its parent class ---
x17a_taxonomic_tree <- fromJSON("input/tax_nodes.json")

x15_taxonomic_tree <- x17a_taxonomic_tree %>%
  select(compound_class = name, chemont_id, CHEMONT.ID_parent = parent_chemont_id) %>%
  left_join(
    x17a_taxonomic_tree %>% select(parent_compound.class = name, CHEMONT.ID = chemont_id),
    by = c("CHEMONT.ID_parent" = "CHEMONT.ID")
  ) %>%
  select(compound_class, parent_compound.class)

rm(x17a_taxonomic_tree)

# --- Parent classes up to 9 levels ---
x15_SIRIUS.summaries_filter_elements_MZmine <- x14_SIRIUS.summaries_filter_elements_MZmine %>%
  left_join(x15_taxonomic_tree, by = "compound_class") %>%
  rename(parent_compound.class_up1 = parent_compound.class) %>%
  left_join(x15_taxonomic_tree, by = c("parent_compound.class_up1" = "compound_class")) %>%
  rename(parent_compound.class_up2 = parent_compound.class) %>%
  left_join(x15_taxonomic_tree, by = c("parent_compound.class_up2" = "compound_class")) %>%
  rename(parent_compound.class_up3 = parent_compound.class) %>%
  left_join(x15_taxonomic_tree, by = c("parent_compound.class_up3" = "compound_class")) %>%
  rename(parent_compound.class_up4 = parent_compound.class) %>%
  left_join(x15_taxonomic_tree, by = c("parent_compound.class_up4" = "compound_class")) %>%
  rename(parent_compound.class_up5 = parent_compound.class) %>%
  left_join(x15_taxonomic_tree, by = c("parent_compound.class_up5" = "compound_class")) %>%
  rename(parent_compound.class_up6 = parent_compound.class) %>%
  left_join(x15_taxonomic_tree, by = c("parent_compound.class_up6" = "compound_class")) %>%
  rename(parent_compound.class_up7 = parent_compound.class) %>%
  left_join(x15_taxonomic_tree, by = c("parent_compound.class_up7" = "compound_class")) %>%
  rename(parent_compound.class_up8 = parent_compound.class) %>%
  left_join(x15_taxonomic_tree, by = c("parent_compound.class_up8" = "compound_class")) %>%
  rename(parent_compound.class_up9 = parent_compound.class)

rm(x14_SIRIUS.summaries_filter_elements_MZmine)

# CCs predicted by SIRIUS
x16a_SIRIUS.summaries_filter_elements_MZmine_whole.taxonomic.tree <- x15_SIRIUS.summaries_filter_elements_MZmine %>%
  select(-(parent_compound.class_up1 : parent_compound.class_up9))

# Parent classes (one row per peak and parent class)
x16b_SIRIUS.summaries_filter_elements_MZmine_whole.taxonomic.tree <- x15_SIRIUS.summaries_filter_elements_MZmine %>%
  select(Sirius_masses, mode, ID, parent_compound.class_up1 : parent_compound.class_up9) %>%
  pivot_longer(
    parent_compound.class_up1 : parent_compound.class_up9,
    names_to = "compound_class_category",
    values_to = "compound_class"
  ) %>%
  mutate(compound_class_category = "parent.compound.class (added according to ClassyFire taxonomic tree)") %>%
  filter(compound_class != "NA") %>%
  distinct()

rm(x15_SIRIUS.summaries_filter_elements_MZmine)

x17_SIRIUS.summaries_filter_elements_MZmine_whole.taxonomic.tree <- bind_rows(
  x16a_SIRIUS.summaries_filter_elements_MZmine_whole.taxonomic.tree,
  x16b_SIRIUS.summaries_filter_elements_MZmine_whole.taxonomic.tree
) %>%
  arrange(Sirius_masses, ID, compound_class) %>%
  
  # Parent classes already predicted by SIRIUS are not added twice
  group_by(Sirius_masses, ID, mode, compound_class) %>%
  mutate(n = n()) %>%
  ungroup() %>%
  filter(!(compound_class_category == "parent.compound.class (added according to ClassyFire taxonomic tree)" & n > 1)) %>%
  select(-n) %>%
  
  arrange(Sirius_masses, ID, compound_class) %>%
  
  # Added parent classes: fill the remaining columns (peak information) from the same peak
  group_by(Sirius_masses, ID, mode) %>%
  fill(everything(), .direction = "downup") %>%
  ungroup()

rm(x16a_SIRIUS.summaries_filter_elements_MZmine_whole.taxonomic.tree,
   x16b_SIRIUS.summaries_filter_elements_MZmine_whole.taxonomic.tree)

saveRDS(
  x17_SIRIUS.summaries_filter_elements_MZmine_whole.taxonomic.tree,
  file.path(out_dir, "x17_SIRIUS.summaries_filter_elements_MZmine_whole.taxonomic.tree.rds")
)

# ==============================================================================
# (6) Sample name key: raw data files (mzML) -> sample labels in the publication
# ==============================================================================
# The MZmine column names contain the names of the mzML files, e.g.
# "datafile:231207-27_GWM_4-2006_MP_230830.mzML:height". They are converted to
# the sample names in R exactly as in (2a)-(2c) and linked to the labels of (3b).

# mzML file names (from the column names) and the corresponding sample names in R
read_mzml_files <- function(file, mode, run_date) {
  header <- names(read.csv(file.path(in_dir, file), sep = ";", nrows = 0, check.names = FALSE))
  tibble(mode = mode, header = header[str_detect(header, "^datafile:.*:height$")]) %>%
    mutate(
      mzML_file   = str_remove_all(header, "^datafile:|:height$"),
      sample_name = make.names(header) %>%
        str_remove(paste0("datafile.", run_date, ".")) %>%
        str_remove(".mzML.height") %>%
        sub("^\\d+_", "", .)
    ) %>%
    select(-header)
}

z11_sample_name_key <- bind_rows(
  read_mzml_files("231207_Trottheide-08+1123_SPE_MeOH_NT_ddMS2-ESIpos_mz3.csv", "ESIpos", "231207"),
  read_mzml_files("231204_Trottheide-08+1123_SPE_MeOH_NT_ddMS2-ESIneg_mz3.csv", "ESIneg", "231204")
) %>%
  mutate(cleaned_name = clean_sample_name(str_remove(sample_name, "(_|\\.)rep[0-9]$"))) %>%
  group_by(mode, cleaned_name) %>%
  mutate(n_runs = n()) %>%
  ungroup() %>%
  left_join(select(x12d_Probennamen.Mapping, cleaned_name = old, sample_label = new, group),
            by = "cleaned_name") %>%
  mutate(
    note = case_when(
      str_detect(sample_name, "Blank|blank") ~ "blank (used for blank correction)",
      str_detect(sample_name, "Cal")         ~ "calibration standard (not used)",
      str_detect(sample_name, "QC")          ~ "quality control (not used)",
      str_detect(sample_name, "stagnant")    ~ "stagnant sample (not used)",
      n_runs > 1                             ~ "replicate (mean of the replicates used)",
      TRUE                                   ~ NA_character_
    )
  ) %>%
  select(mode, mzML_file, sample_label, group, note) %>%
  # Sorted by sample name in the publication (both modes of a sample together),
  # runs without sample name (blanks etc.) at the end, grouped by note
  arrange(is.na(sample_label), sample_label, note, mode, mzML_file)

# Every sample of Figure 4 has its raw data file(s) in both ionisation modes,
# and every run is either a labelled sample or explained by a note
stopifnot(
  all(x12d_Probennamen.Mapping$new %in% z11_sample_name_key$sample_label[z11_sample_name_key$mode == "ESIpos"]),
  all(x12d_Probennamen.Mapping$new %in% z11_sample_name_key$sample_label[z11_sample_name_key$mode == "ESIneg"]),
  z11_sample_name_key %>% filter(is.na(sample_label), is.na(note)) %>% nrow() == 0
)

# Column names as in the published table
z11_sample_name_key <- z11_sample_name_key %>%
  select(
    'ionization mode' = mode,
    'mzML file' = mzML_file,
    'sample name in publication (Figure 4, Tables SI 10, SI 11)' = sample_label,
    'sample group (Figure 4)' = group,
    note
  )

write.csv(z11_sample_name_key, file.path(out_dir, "z11_sample_name_key.csv"), row.names = FALSE)

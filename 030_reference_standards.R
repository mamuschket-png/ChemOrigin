# ==============================================================================
# 030 Reference standards
#
# Compound classes (CCs) predicted by SIRIUS/CANOPUS from the MS/MS spectra of
# the reference standards (LC-HRMS, ESI+ and ESI-):
#   (1) CCs predicted by SIRIUS/CANOPUS (probability >= 0.8)
#   (2) MZmine feature IDs, elemental composition, MZmine peak table
#   (3) completion of the CCs by their parent classes (ClassyFire taxonomy)
#
# The original script also processed WWTP effluent samples (Elbe); these are no
# longer part of the study.
#
# Inputs
#   input/030_reference_standards/SIRIUS_Summaries/...   SIRIUS 5.8.6 exports
#   input/030_reference_standards/231223_Test_LC-Mixes2022_ddMS2_ESIpos-export.csv
#   input/030_reference_standards/231222_Test_LC-Mixes2022_ddMS2_ESIneg-export.csv
#   input/tax_nodes.json                                  ClassyFire taxonomy
#
# Output
#   output/030_reference_standards/x07_SIRIUS.summaries_filter_elements_MassDeviation_whole.taxonomic.tree.rds
#   (input of step 040)
#
# Run from the repository root (working directory = repository root).
# ==============================================================================

library(tidyverse)
library(data.table)   # rbindlist(), melt(): fast reshaping of the wide SIRIUS exports
library(jsonlite)     # fromJSON()

in_dir  <- "input/030_reference_standards"
out_dir <- "output/030_reference_standards"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

Sirius_masses_label <- "erweiterter Datensatz, WANA.Standards"   # dataset label used in all later steps


# ==============================================================================
# (1) SIRIUS/CANOPUS: compound classes
# ==============================================================================
# One row per feature, one column per CC ("ClassyFire#..." or "NPC#...") with its
# probability. The number at the end of "id" is NOT the MZmine feature ID; the
# feature ID is added in (2a).
x01_SIRIUSexport_WANA.Standards_ESIpos <- read_tsv(
  file.path(in_dir, "SIRIUS_Summaries/ESIpos/TopHits/predictions.tsv"),
  na = c(""), 
  show_col_types = FALSE
  ) %>%
  mutate(
    mode = "ESIpos",
    Sirius = "v5.8.6; Martin hats prozessiert mit anderen Element_Randbedingungen",
    Sirius_masses = Sirius_masses_label,
    ID_unbekannt.von.was = str_extract(id, "\\d{1,5}$")
  ) %>%
  select(-id, -name) %>%
  relocate(ID_unbekannt.von.was, adduct, molecularFormula, mode, Sirius, Sirius_masses)

x01_SIRIUSexport_WANA.Standards_ESIneg <- read_tsv(
  file.path(in_dir, "SIRIUS_Summaries/ESIneg/TopHits/predictions_neg.tsv"),
  na = c(""), 
  show_col_types = FALSE
) %>%
  mutate(
    mode = "ESIneg",
    Sirius = "v5.8.6; Martin hats prozessiert mit anderen Element_Randbedingungen",
    Sirius_masses = Sirius_masses_label,
    ID_unbekannt.von.was = str_extract(id, "\\d{1,5}$")
  ) %>%
  select(-id, -name) %>%
  relocate(ID_unbekannt.von.was, adduct, molecularFormula, mode, Sirius, Sirius_masses)

# Combine both modes; keep features with accepted adducts
x01_SIRIUS.summaries <- rbindlist(list(
  setDT(x01_SIRIUSexport_WANA.Standards_ESIpos),
  setDT(x01_SIRIUSexport_WANA.Standards_ESIneg)
))

x01_SIRIUS.summaries <- x01_SIRIUS.summaries[
  (mode == "ESIpos" &
     (adduct == "[M + H]+" |
        adduct == "[M + H3N + H]+" |
        adduct == "[M - H2O + H]+" |
        adduct == "[M - H4O2 + H]+" |
        adduct == "[M + Na]+")
  ) |
    (mode == "ESIneg" &
       (adduct == "[M - H]-" |
          adduct == "[M - H2O - H]-")
    )
]

# Long format (one row per feature and CC), CCs with probability >= threshold
x01_SIRIUS.summaries <- melt(
  x01_SIRIUS.summaries,
  id.vars = 1:6,                                    # ID_unbekannt.von.was ... Sirius_masses
  measure.vars = 7:ncol(x01_SIRIUS.summaries),      # CC columns
  variable.name = "Sirius_compound_class",
  value.name = "Sirius_probability"
)
x01_SIRIUS.summaries[, Sirius_probability := as.double(Sirius_probability)]

threshold <- 0.8

x01_SIRIUS.summaries_filter <- as_tibble(x01_SIRIUS.summaries[Sirius_probability >= threshold]) %>%
  separate(Sirius_compound_class, sep = "#", into = c("compound_class_category", "compound_class"))

rm(
  x01_SIRIUS.summaries, 
  x01_SIRIUSexport_WANA.Standards_ESIpos, 
  x01_SIRIUSexport_WANA.Standards_ESIneg
  )


# ==============================================================================
# (2) MZmine feature ID, elemental composition, MZmine peak table
# ==============================================================================

# ------------------------------------------------------------------------------
# (2a) MZmine feature ID (from the SIRIUS export "TopHitsWithAdducts")
# ------------------------------------------------------------------------------
x02_SIRIUSexport_ClassyFire_NPC <- bind_rows(
  read_tsv(
    file.path(in_dir, "SIRIUS_Summaries/ESIpos/TopHitsWithAdducts/canopus_formula_summary_adducts.tsv"),
    na = c(""), 
    show_col_types = FALSE
    ) %>%
    mutate(mode = "ESIpos"),
  
  read_tsv(
    file.path(in_dir, "SIRIUS_Summaries/ESIneg/TopHitsWithAdducts/canopus_formula_summary_adducts.tsv"),
    na = c(""), 
    show_col_types = FALSE
    ) %>%
    mutate(mode = "ESIneg")
  ) %>%
  
  mutate(
    Sirius_masses = Sirius_masses_label,
    ID_unbekannt.von.was = str_extract(id, "\\d{1,5}$")
  ) %>%
  select(
    ID = featureId, 
    ID_unbekannt.von.was, 
    mode, 
    Sirius_masses, 
    adduct
    )

x02_SIRIUS.summaries_filter <- x01_SIRIUS.summaries_filter %>%
  left_join(
    x02_SIRIUSexport_ClassyFire_NPC, 
    by = c("ID_unbekannt.von.was", "mode", "Sirius_masses", "adduct")
    ) %>%
  relocate(ID) %>%
  select(-ID_unbekannt.von.was) %>%
  arrange(Sirius_masses, mode, ID)

rm(
  x01_SIRIUS.summaries_filter, 
  x02_SIRIUSexport_ClassyFire_NPC
  )


# ------------------------------------------------------------------------------
# (2b) Elemental composition of the molecular formula (one column per element)
# ------------------------------------------------------------------------------
x03x_elemental_composition <- x02_SIRIUS.summaries_filter %>%
  group_by(Sirius_masses, mode, ID) %>%
  summarise(
    molecularFormula = unique(molecularFormula)
    ) %>%
  ungroup() %>%
  
  mutate(
    components = str_extract_all(molecularFormula, "[A-Z][a-z]?[0-9]*")
    ) %>%
  unnest_longer(components) %>%
  mutate(
    element  = str_extract(components, "[A-Z][a-z]?"),
    quantity = str_extract(components, "[0-9]+"),
    quantity = if_else(is.na(quantity), 1L, as.integer(quantity))
  ) %>%
  select(-components, -molecularFormula) %>%
  pivot_wider(
    names_from = element, 
    values_from = quantity, 
    values_fill = 0
    )

x03_SIRIUS.summaries_filter_elements <- x02_SIRIUS.summaries_filter %>%
  left_join(
    x03x_elemental_composition, 
    by = c("Sirius_masses", "ID", "mode")
    )

rm(
  x02_SIRIUS.summaries_filter, 
  x03x_elemental_composition
  )


# ------------------------------------------------------------------------------
# (2c) MZmine peak table: retention time, m/z, intensities, target list annotation
# ------------------------------------------------------------------------------
x05x_MZmine_Output_ESIpos_Short <- read.csv(
  file.path(in_dir, "231223_Test_LC-Mixes2022_ddMS2_ESIpos-export.csv"),
  sep = ";", 
  dec = ".", 
  header = TRUE, 
  na.strings = c("")
  ) %>%
  
  mutate(
    mode_MZmine = "ESIpos", 
    Sirius_masses = Sirius_masses_label
    ) %>%
  select(
    Sirius_masses,
    ID = id,
    rt,
    mz,
    mode_MZmine,
    MZMine_compound_db_identity.compound_name = compound_db_identity.compound_name,
    MZMine_compound_db_identity.compound_annotation_score = compound_db_identity.compound_annotation_score,
    MZMine_adducts_group = feature_group,   # adducts of the same compound share one group
    ends_with(".height"),
    -contains("Blank"),
    -contains("Calib")
  ) %>%
  # Two runs with identical names: numbered
  rename(
    datafile.231223.03_Std500ngmL.1.raw.height = datafile.231223.03_Std500ngmL.raw.height,
    datafile.231223.38_Std500ngmL.2.raw.height = datafile.231223.38_Std500ngmL.raw.height
  ) %>%
  rename_with(~ str_remove(., "datafile\\.\\d+\\.\\d+_")) %>%
  rename_with(~ str_remove(., ".raw.height"))

x05x_MZmine_Output_ESIneg_Short <- read.csv(
  file.path(in_dir, "231222_Test_LC-Mixes2022_ddMS2_ESIneg-export.csv"),
  sep = ";", 
  dec = ".", 
  header = TRUE, 
  na.strings = c("")
  ) %>%
  mutate(
    mode_MZmine = "ESIneg", 
    Sirius_masses = Sirius_masses_label
    ) %>%
  select(
    Sirius_masses,
    ID = id,
    rt,
    mz,
    mode_MZmine,
    MZMine_compound_db_identity.compound_name = compound_db_identity.compound_name,
    MZMine_compound_db_identity.compound_annotation_score = compound_db_identity.compound_annotation_score,
    MZMine_adducts_group = feature_group,
    ends_with(".height"),
    -contains("Blank"),
    -contains("Calib")
  ) %>%
  rename(
    datafile.231222.03_Std500ngmL.1.mzML.height = datafile.231222.03_Std500ngmL.mzML.height,
    datafile.231222.38_Std500ngmL.2.mzML.height = datafile.231222.38_Std500ngmL.mzML.height
  ) %>%
  rename_with(~ str_remove(., "datafile\\.\\d+\\.\\d+_")) %>%
  rename_with(~ str_remove(., ".mzML.height"))

x04x_MZmine_Output_ESIposneg <- bind_rows(
  x05x_MZmine_Output_ESIpos_Short, 
  x05x_MZmine_Output_ESIneg_Short
  )

x04_SIRIUS.summaries_filter_elements_MassDeviation <- x03_SIRIUS.summaries_filter_elements %>%
  mutate(
    ID = as.integer(ID)
    ) %>%
  left_join(
    x04x_MZmine_Output_ESIposneg, 
    by = c("Sirius_masses", "ID", "mode" = "mode_MZmine")
    ) %>%
  relocate(ID) %>%
  relocate(mz, .after = ID) %>%
  relocate(rt, .after = mz) %>%
  relocate(mode, .after = rt)

rm(
  x03_SIRIUS.summaries_filter_elements, 
  x04x_MZmine_Output_ESIposneg,
  x05x_MZmine_Output_ESIpos_Short, 
  x05x_MZmine_Output_ESIneg_Short
  )


# ==============================================================================
# (3) Completion of the CCs by their parent classes (ClassyFire taxonomy)
# ==============================================================================
# SIRIUS does not always report all parent classes of a predicted CC. Missing
# parent classes are added from the ClassyFire taxonomy (up to 9 levels).

# --- Taxonomy: CC and its parent class ---
x17a_taxonomic_tree <- fromJSON("input/tax_nodes.json")

x05_taxonomic_tree <- x17a_taxonomic_tree %>%
  select(
    compound_class = name, 
    chemont_id, 
    CHEMONT.ID_parent = parent_chemont_id
    ) %>%
  left_join(
    x17a_taxonomic_tree %>% select(parent_compound.class = name, CHEMONT.ID = chemont_id),
    by = c("CHEMONT.ID_parent" = "CHEMONT.ID")
  ) %>%
  select(compound_class, parent_compound.class)

rm(x17a_taxonomic_tree)

# --- Parent classes up to 9 levels (NPC classes are not used) ---
x05_SIRIUS.summaries_filter_elements_MassDeviation <- x04_SIRIUS.summaries_filter_elements_MassDeviation %>%
  filter(compound_class_category != "NPC") %>%
  left_join(x05_taxonomic_tree, by = "compound_class") %>%
  rename(parent_compound.class_up1 = parent_compound.class) %>%
  left_join(x05_taxonomic_tree, by = c("parent_compound.class_up1" = "compound_class")) %>%
  rename(parent_compound.class_up2 = parent_compound.class) %>%
  left_join(x05_taxonomic_tree, by = c("parent_compound.class_up2" = "compound_class")) %>%
  rename(parent_compound.class_up3 = parent_compound.class) %>%
  left_join(x05_taxonomic_tree, by = c("parent_compound.class_up3" = "compound_class")) %>%
  rename(parent_compound.class_up4 = parent_compound.class) %>%
  left_join(x05_taxonomic_tree, by = c("parent_compound.class_up4" = "compound_class")) %>%
  rename(parent_compound.class_up5 = parent_compound.class) %>%
  left_join(x05_taxonomic_tree, by = c("parent_compound.class_up5" = "compound_class")) %>%
  rename(parent_compound.class_up6 = parent_compound.class) %>%
  left_join(x05_taxonomic_tree, by = c("parent_compound.class_up6" = "compound_class")) %>%
  rename(parent_compound.class_up7 = parent_compound.class) %>%
  left_join(x05_taxonomic_tree, by = c("parent_compound.class_up7" = "compound_class")) %>%
  rename(parent_compound.class_up8 = parent_compound.class) %>%
  left_join(x05_taxonomic_tree, by = c("parent_compound.class_up8" = "compound_class")) %>%
  rename(parent_compound.class_up9 = parent_compound.class)

rm(x04_SIRIUS.summaries_filter_elements_MassDeviation)

# CCs predicted by SIRIUS
x06a_SIRIUS.summaries_filter_elements_MassDeviation_whole.taxonomic.tree <- x05_SIRIUS.summaries_filter_elements_MassDeviation %>%
  select(
    -(parent_compound.class_up1 : parent_compound.class_up9)
    )

# Parent classes (one row per feature and parent class)
x06b_SIRIUS.summaries_filter_elements_MassDeviation_whole.taxonomic.tree <- x05_SIRIUS.summaries_filter_elements_MassDeviation %>%
  select(
    Sirius_masses, 
    mode, 
    ID, 
    parent_compound.class_up1 : parent_compound.class_up9
    ) %>%
  pivot_longer(
    parent_compound.class_up1 : parent_compound.class_up9,
    names_to = "compound_class_category",
    values_to = "compound_class"
  ) %>%
  mutate(
    compound_class_category = "parent.compound.class (added according to ClassyFire taxonomic tree)"
    ) %>%
  filter(compound_class != "NA") %>%
  distinct()

rm(x05_SIRIUS.summaries_filter_elements_MassDeviation)

x07_SIRIUS.summaries_filter_elements_MassDeviation_whole.taxonomic.tree <- bind_rows(
  x06a_SIRIUS.summaries_filter_elements_MassDeviation_whole.taxonomic.tree,
  x06b_SIRIUS.summaries_filter_elements_MassDeviation_whole.taxonomic.tree
  ) %>%
  arrange(Sirius_masses, ID, compound_class) %>%
  
  # Parent classes already predicted by SIRIUS are not added twice
  group_by(Sirius_masses, ID, mode, compound_class) %>%
  mutate(n = n()) %>%
  ungroup() %>%
  filter(
    !(compound_class_category == "parent.compound.class (added according to ClassyFire taxonomic tree)" & n > 1)
    ) %>%
  select(-n) %>%
  
  arrange(Sirius_masses, ID, compound_class) %>%
  
  # Added parent classes: fill the remaining columns (feature information) from the same feature
  group_by(Sirius_masses, ID, mode) %>%
  fill(everything(), .direction = "downup") %>%
  ungroup()

rm(
  x06a_SIRIUS.summaries_filter_elements_MassDeviation_whole.taxonomic.tree,
  x06b_SIRIUS.summaries_filter_elements_MassDeviation_whole.taxonomic.tree
  )

saveRDS(
  x07_SIRIUS.summaries_filter_elements_MassDeviation_whole.taxonomic.tree,
  file.path(out_dir, "x07_SIRIUS.summaries_filter_elements_MassDeviation_whole.taxonomic.tree.rds")
)
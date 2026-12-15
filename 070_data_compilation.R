# ==============================================================================
# 070 Data compilation
#
# Combines the compound class (CC) annotations of all datasets into one long
# table (one row per compound x CC):
#   (a) reference standards        CCs from ClassyFire and from SIRIUS/CANOPUS
#   (b) Trottheide water samples   CCs from SIRIUS/CANOPUS, incl. cluster groups
#   (d) compounds of anthropogenic origin (NORMAN SusDat)   CCs from ClassyFire
#   (e) naturally occurring compounds                       CCs from ClassyFire
# (d) and (e) form the training data of the model.
#
# Inputs
#   output/010_anthropogens/a09_anthropogens_compound.classes_whole.taxonomic.tree.rds
#   output/020_natural/a09_natural.compounds_compound.classes_whole.taxonomic.tree.rds
#   output/040_canopus_evaluation/x26b3_WANA.Standards_Vgl.ALLE_Stoffklassen.Kategorien.rds
#   output/050_trottheide/x17_SIRIUS.summaries_filter_elements_MZmine_whole.taxonomic.tree.rds
#
# Output
#   output/070_data_compilation/c08_All.Together.rds   (input of 090_feature_matrix.R)
#
# Note on row order: the rows are deliberately NOT re-sorted. The row order of
# c08 determines the row order of the feature matrix (090) and thereby the
# train/test split in the Python notebook.
# ==============================================================================

library(tidyverse)

out_dir <- "output/070_data_compilation"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)


# ==============================================================================
# (1a) Reference standards
# ==============================================================================
c01a_WANA.Standards <- readRDS(
  "output/040_canopus_evaluation/x26b3_WANA.Standards_Vgl.ALLE_Stoffklassen.Kategorien.rds"
)

# For standards measured in both ionisation modes, only the mode with more
# SIRIUS-annotated CCs is kept.
# Note: standards from ESIneg are labelled "ESIpos" in `mode` (as in the
# original analysis). This affects only the ID label of the standards and is
# kept unchanged so that c08 is reproduced exactly.
c01b_WANA.Standards <- c01a_WANA.Standards %>%
  mutate(
    WANA.Standards_SIRIUS = case_when(
      SIRIUS_ESIpos == "yes" & Besserer.Mode.in.SIRIUS_Basis.n.Stoffklassen == "ESIpos" ~ "ESIpos",
      SIRIUS_ESIneg == "yes" & Besserer.Mode.in.SIRIUS_Basis.n.Stoffklassen == "ESIneg" ~ "ESIneg",
      SIRIUS_ESIpos != "yes" & SIRIUS_ESIneg != "yes"                                   ~ "no"
    ),
    mode = case_when(
      WANA.Standards_SIRIUS == "ESIpos" ~ "ESIpos",
      WANA.Standards_SIRIUS == "ESIneg" ~ "ESIpos",
      WANA.Standards_SIRIUS != "ESIpos" & WANA.Standards_SIRIUS != "ESIneg" ~ "-"
    ),
    source = "erweiterter Datensatz, WANA.Standards",
    compound_class_category = "entfernt im Skript <WANA_Standards_V2>"
  ) %>%
  rename(WANA.Standards_ClassyFire = ClassyFire) %>%
  select(
    source,
    WANA_ID,
    mode,
    compound_name,
    compound_class,
    compound_class_category,
    determined.by.ClassyFire = WANA.Standards_ClassyFire,
    determined.by.SIRIUS     = WANA.Standards_SIRIUS
  ) %>%
  mutate(dummi = "WANA.ID") %>%
  unite(dummi, WANA_ID, sep = "_", col = "ID", remove = TRUE)

# Long format: one block for CCs from ClassyFire, one for CCs from SIRIUS
c01c_WANA.Standards <- c01b_WANA.Standards %>%
  pivot_longer(
    determined.by.ClassyFire : determined.by.SIRIUS,
    names_to  = "Data",
    values_to = "filtern"
  ) %>%
  filter(filtern != "no") %>%
  select(-filtern) %>%
  mutate(
    Data = case_when(
      Data == "determined.by.ClassyFire" ~ "(a) WANA Standards (ClassyFire)",
      Data == "determined.by.SIRIUS"     ~ "(a) WANA Standards (SIRIUS)"
    ),
    mode = if_else(
      Data == "(a) WANA Standards (ClassyFire)", 
      "-", 
      mode
      )
  ) %>%
  arrange(Data, ID, compound_class) %>%
  
  # ID with ionisation mode for the SIRIUS block (e.g. "ID_WANA.ID_1234_ESIpos")
  mutate(
    ID_old = as.character(ID), 
    dummi = "ID"
    ) %>%
  unite(dummi, ID_old, mode, sep = "_", col = "ID_new", remove = FALSE) %>%
  select(-dummi, -ID_old) %>%
  mutate(
    ID = if_else(
      Data == "(a) WANA Standards (ClassyFire)", 
      ID, 
      ID_new
      )
    ) %>%
  select(-ID_new)


# ==============================================================================
# (1b) Trottheide water samples
# ==============================================================================
c02a_Trottheide <- readRDS(
  "output/050_trottheide/x17_SIRIUS.summaries_filter_elements_MZmine_whole.taxonomic.tree.rds"
)

c02b_Trottheide <- c02a_Trottheide %>%
  rename(
    Trottheide.Cluster.Nr  = cluster.number,
    Trottheide.Cluster.von = cluster_von
  ) %>%
  mutate(
    determined.by.SIRIUS = if_else(is.na(compound_class), "-", "yes"),
    source = "Trottheide",
    ID_old = as.character(ID),
    dummi  = "ID"
  ) %>%
  # ID with ionisation mode (e.g. "ID_1161_ESIpos")
  unite(dummi, ID_old, mode, sep = "_", col = "ID", remove = FALSE) %>%
  select(-dummi, -ID_old) %>%
  relocate(ID)


# ==============================================================================
# (1c) Training data: compounds of anthropogenic and natural origin
# ==============================================================================
c04_compounds.of.anthropogenic.origin_NORMAN.Sus.Dat <- readRDS(
  "output/010_anthropogens/a09_anthropogens_compound.classes_whole.taxonomic.tree.rds"
) %>%
  mutate(
    mode = "-",
    Data = "(d) Compounds of anthropogenic origin (NORMAN SusDat)"
  )

c05_compounds.of.natural.origin <- readRDS(
  "output/020_natural/a09_natural.compounds_compound.classes_whole.taxonomic.tree.rds"
) %>%
  mutate(
    mode = "-",
    Data = "(e) Naturally occurring compounds"
  ) %>%
  rename(Monoiso_Mass = exact_molecular_weight)


# ==============================================================================
# (2) Combine all datasets
# ==============================================================================
c08_All.Together <- bind_rows(
  c01c_WANA.Standards,
  c02b_Trottheide
) %>%
  select(
    ID,
    compound_class,
    compound_class_category,
    mode,
    adduct,
    Trottheide.Cluster.von,
    Data,
    source
  ) %>%
  
  # Trottheide: data group = cluster group of the hierarchical clustering (050)
  mutate(
    Data = case_when(
      source == "erweiterter Datensatz, WANA.Standards" ~ Data,
      
      source == "Trottheide" & Trottheide.Cluster.von == "Unspecific"                   ~ "(b1) Unspecific",
      source == "Trottheide" & Trottheide.Cluster.von == "LW & Effluent GWA 1"          ~ "(b2) LW & Effluent GWA 1",
      source == "Trottheide" & Trottheide.Cluster.von == "LW & Effluent GWA 1 & RW (1)" ~ "(b3) LW & Effluent GWA 1 & RW (1)",
      source == "Trottheide" & Trottheide.Cluster.von == "LW"                           ~ "(b4) LW",
      source == "Trottheide" & Trottheide.Cluster.von == "LW & Effluent GWA 1 & RW (2)" ~ "(b5) LW & Effluent GWA 1 & RW (2)",
      source == "Trottheide" & Trottheide.Cluster.von == "LW & RW"                      ~ "(b6) LW & RW",
      source == "Trottheide" & Trottheide.Cluster.von == "IDs zum Clustern genutzt aber keinem Cluster zugeordnet" ~
        "(b7) IDs zum Clustern genutzt aber keinem Cluster zugeordnet",
      source == "Trottheide" & Trottheide.Cluster.von == "IDs nicht zum Clustern genutzt" ~
        "(b8) IDs nicht zum Clustern genutzt"
    )
  ) %>%
  select(-source) %>%
  
  bind_rows(
    c04_compounds.of.anthropogenic.origin_NORMAN.Sus.Dat,
    c05_compounds.of.natural.origin
  ) %>%
  
  # The two training datasets spell the SMILES column differently
  mutate(MSready_SMILES = coalesce(MSready_SMILES, Msready_SMILES)) %>%
  select(-Msready_SMILES)

# Every row must belong to a data group
stopifnot(!anyNA(c08_All.Together$Data))
print(count(c08_All.Together, Data))

saveRDS(c08_All.Together, file.path(out_dir, "c08_All.Together.rds"))

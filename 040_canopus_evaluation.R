# ==============================================================================
# 040 CANOPUS evaluation
#
# Evaluation of the compound classes (CCs) predicted by SIRIUS/CANOPUS from the
# MS/MS spectra of the reference standards against the CCs assigned by
# ClassyFire from their structures (InChIKeys):
#   (1) ClassyFire CCs of the reference standards (saved API responses),
#       completed by their parent classes (ClassyFire taxonomy)
#   (2) SIRIUS CCs of the reference standards (step 030): one peak per standard
#   (3) combination of both sources; comparison per standard and CC
#   (4) evaluation metrics per CC (precision, recall, MCC), macro/micro averages
#
# Inputs
#   precomputed/040_canopus_evaluation/classyfire_results.rds   ClassyFire API responses
#   input/040_canopus_evaluation/Overview_LCHRMS+GC-HRMS_2022_new_categories NEU CSV.csv
#                                                               list of reference standards
#   input/040_canopus_evaluation/von.duerkop.et.al.csv          results of Duehrkop et al. (Table SI 15)
#   input/tax_nodes.json                                        ClassyFire taxonomy
#   output/030_reference_standards/x07_SIRIUS.summaries_filter_elements_MassDeviation_whole.taxonomic.tree.rds
#
# Outputs (output/040_canopus_evaluation/)
#   x26b3_WANA.Standards_Vgl.ALLE_Stoffklassen.Kategorien.rds   input of 070_data_compilation.R
#   x41_evaluation.metrics.per.CC_both.modes_FIGURE.jpg          Figure 2
#   x41_evaluation.metrics.per.CC_both.modes_FIGURE_SHORT.jpg    part of Figure 1 (study scheme)
#   x41_evaluation.metrics.per.CC_both.modes_SI_top.bottom.MCC.rich.CCs.xlsx   Table 1
#   x27x_740.compounds.SI.xlsx                                   Table SI 1
#   x40a_CCs_xboth.ESI.modes_SI.xlsx                             Table SI 13
#   x41_evaluation.metrics.per.CC_both.modes_SI.xlsx             Table SI 14
#   x42d_micro.and.macro.metrics.xlsx                            Table SI 15
#
# Run from the repository root (working directory = repository root).
# ==============================================================================

library(tidyverse)
library(jsonlite)   # fromJSON()

in_dir  <- "input/040_canopus_evaluation"
out_dir <- "output/040_canopus_evaluation"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)


# ==============================================================================
# (1) ClassyFire CCs of the reference standards
# ==============================================================================
x10_WANA.Standards_all.Infos <- read.csv(
  file.path(in_dir, "Overview_LCHRMS+GC-HRMS_2022_new_categories NEU CSV.csv"),
  sep = ";", 
  dec = ".", 
  header = TRUE
)

x10_WANA.Standards.Short <- x10_WANA.Standards_all.Infos %>%
  select(
    WANA_Standard = Standard,
    WANA_SMILES = SMILES,
    WANA_InChIKey = InChIKey,
    WANA_Summenformel = FORMULA
  ) %>%
  mutate(
    # ID = number at the beginning of the name
    WANA_ID = str_extract(WANA_Standard, "^\\d{1,4}")
    )   


# ------------------------------------------------------------------------------
# (1a) ClassyFire API responses -> table
# ------------------------------------------------------------------------------
# ClassyFire was queried via its API (R package classyfireR, get_classification())
# with the InChIKeys of all 1,271 standards; 1,161 were classified. By default, the saved
# responses are loaded. With RUN_CLASSYFIRE <- TRUE, the API is queried again
# (requires classyfireR and an available ClassyFire web service); the responses
# are then saved to and read from out_dir instead.
RUN_CLASSYFIRE <- FALSE

classyfire_file <- if (RUN_CLASSYFIRE) {
  file.path(out_dir, "classyfire_results.rds")
} else {
  "precomputed/040_canopus_evaluation/classyfire_results.rds"
}

if (RUN_CLASSYFIRE) {
  library(classyfireR)   # get_classification()

  # Resume an interrupted query
  results_list <- if (file.exists(classyfire_file)) readRDS(classyfire_file) else list()

  # Query one InChIKey; retry until a response is received or the timeout is reached
  get_classification_with_timeout <- function(compound_id, timeout = 300) {
    start_time <- Sys.time()
    result <- NULL
    repeat {
      try({
        result <- get_classification(compound_id)
        break
      }, silent = TRUE)
      if (difftime(Sys.time(), start_time, units = "secs") > timeout) {
        warning(paste("Timeout reached for compound:", compound_id))
        break
      }
      Sys.sleep(1)   # avoid overloading the API
    }
    result
  }

  for (compound_id in unique(na.omit(x10_WANA.Standards.Short$WANA_InChIKey))) {
    if (!is.null(results_list[[compound_id]])) next   # already queried
    classification <- get_classification_with_timeout(compound_id)
    if (!is.null(classification)) {
      results_list[[compound_id]] <- classification
      saveRDS(results_list, classyfire_file)          # save after each compound
    } else {
      warning(paste("No response for compound:", compound_id))
    }
  }
}

x11a_WANA.Standards_API.ClassyFire_list <- readRDS(classyfire_file)

# Hierarchy levels (kingdom ... level 11) of one compound as one row
extract_info <- function(compound, compound_id) {
  source    <- if (!is.null(compound@meta$source)) compound@meta$source else NA
  timestamp <- if (!is.null(compound@meta$timestamp)) compound@meta$timestamp else NA

  classification_wide <- compound@classification %>%
    select(Level, Classification) %>%
    pivot_wider(names_from = Level, values_from = Classification, values_fill = NA)

  result <- data.frame(ID = compound_id, Source = source, Timestamp = timestamp, stringsAsFactors = FALSE)

  # Same columns in the same order for all compounds
  all_levels <- c("kingdom", "superclass", "class", "subclass", "level 5", "level 6",
                  "level 7", "level 8", "level 9", "level 10", "level 11")
  for (level in all_levels) {
    if (!level %in% names(classification_wide)) {
      classification_wide[[level]] <- NA
    }
  }
  classification_wide <- classification_wide[all_levels]

  cbind(result, classification_wide)
}

compound_list_df <- lapply(names(x11a_WANA.Standards_API.ClassyFire_list), function(compound_id) {
  extract_info(x11a_WANA.Standards_API.ClassyFire_list[[compound_id]], compound_id)
})

x11b_WANA.Standards_API.ClassyFire_tibble <- do.call(rbind, compound_list_df) %>%
  select(
    InChIKey = ID,
    a0_ClassyFire.kingdom = kingdom,
    a_ClassyFire.superclass = superclass,
    b_ClassyFire.class = class,
    c_ClassyFire.subclass = subclass,
    d_ClassyFire.level.5 = `level 5`,
    d2_ClassyFire.level.6 = `level 6`,
    d3_ClassyFire.level.7 = `level 7`,
    d4_ClassyFire.level.8 = `level 8`,
    d5_ClassyFire.level.9 = `level 9`,
    d6_ClassyFire.level.10 = `level 10`,
    d7_ClassyFire.level.11 = `level 11`
  )

rm(compound_list_df)

x11c_WANA.Standards_API.ClassyFire_pre <- x11b_WANA.Standards_API.ClassyFire_tibble %>%
  pivot_longer(
    a0_ClassyFire.kingdom : d7_ClassyFire.level.11,
    names_to = "compound_class_category",
    values_to = "compound_class"
  ) %>%
  left_join(
    x10_WANA.Standards.Short, 
    by = c("InChIKey" = "WANA_InChIKey")
    ) %>%
  filter(InChIKey != "BRMWTNUJHUMWMS-LURJTMIESA-N") %>%   # no WANA ID found for this InChIKey
  mutate(
    n_WANA_compounds = n_distinct(InChIKey)
    ) %>%
  rename(WANA_InChIKey = InChIKey)

# Most specific class = last non-missing level
x11d_WANA.Standards_API.ClassyFire_pre2 <- x11c_WANA.Standards_API.ClassyFire_pre %>%
  group_by(WANA_ID) %>%
  reframe(
    k_ClassyFire.most.specific.class = last(na.omit(compound_class)),
    WANA_InChIKey = unique(WANA_InChIKey),
    WANA_Standard = unique(WANA_Standard),
    WANA_SMILES = unique(WANA_SMILES),
    WANA_Summenformel = unique(WANA_Summenformel),
    n_WANA_compounds = unique(n_WANA_compounds)
  ) %>%
  ungroup() %>%
  rename(compound_class = k_ClassyFire.most.specific.class) %>%
  mutate(compound_class_category = "k_ClassyFire.most.specific.class")

x11e_WANA.Standards_API.ClassyFire_kingdom.bis.levelx <- bind_rows(
  x11c_WANA.Standards_API.ClassyFire_pre,
  x11d_WANA.Standards_API.ClassyFire_pre2
  ) %>%
  arrange(WANA_ID, compound_class_category) %>%
  relocate(WANA_ID) %>%
  relocate(WANA_Standard, .after = WANA_ID) %>%
  relocate(WANA_SMILES, .after = WANA_InChIKey) %>%
  relocate(WANA_Summenformel, .after = WANA_SMILES)

rm(
  x11b_WANA.Standards_API.ClassyFire_tibble, 
  x11c_WANA.Standards_API.ClassyFire_pre, 
  x11d_WANA.Standards_API.ClassyFire_pre2
  )


# ------------------------------------------------------------------------------
# (1b) Direct parent and alternative parents
# ------------------------------------------------------------------------------
# One direct parent per compound
x11f_WANA.Standards_ClassyFire_direct.parent <- tibble(
  name = names(x11a_WANA.Standards_API.ClassyFire_list),
  direct_parent_name = map_chr(x11a_WANA.Standards_API.ClassyFire_list, ~ .x@direct_parent[["name"]])
)

# Varying number of alternative parents: one column each
x11f_WANA.Standards_ClassyFire_alternative.parents <- tibble(
  name = names(x11a_WANA.Standards_API.ClassyFire_list)
) %>%
  bind_cols(map_dfr(x11a_WANA.Standards_API.ClassyFire_list, ~ {
    tibble(!!!setNames(as.list(.x@alternative_parents[["name"]]),
                       paste0("alternative_parent_name_", seq_along(.x@alternative_parents[["name"]]))))
  }))

x11g_WANA.Standards_ClassyFire_direct.and.alternative.parents <- x11f_WANA.Standards_ClassyFire_alternative.parents %>%
  left_join(x11f_WANA.Standards_ClassyFire_direct.parent, by = "name") %>%
  pivot_longer(
    alternative_parent_name_1 : direct_parent_name,
    names_to = "compound_class_category",
    values_to = "compound_class"
  ) %>%
  filter(compound_class != "NA") %>%
  rename(InChIKey = name) %>%
  left_join(
    x10_WANA.Standards_all.Infos, 
    by = "InChIKey"
    ) %>%
  select(WANA_ID, InChIKey, compound_class_category, compound_class)

rm(
  x11f_WANA.Standards_ClassyFire_alternative.parents, 
  x11f_WANA.Standards_ClassyFire_direct.parent
  )


# ------------------------------------------------------------------------------
# (1c) All ClassyFire CCs: hierarchy levels, direct parent, alternative parents
# ------------------------------------------------------------------------------
x12a_WANA.Standards_API.ClassyFire <- x11e_WANA.Standards_API.ClassyFire_kingdom.bis.levelx %>%
  mutate(
    WANA_ID = as.double(WANA_ID)
    ) %>%
  bind_rows(x11g_WANA.Standards_ClassyFire_direct.and.alternative.parents) %>%
  mutate(
    compound_class_category = str_replace(compound_class_category, "^alternative_parent_name", "y_alternative_parent_name"),
    compound_class_category = case_when(
      compound_class_category == "direct_parent_name" ~ "x_direct_parent_name",
      compound_class_category != "direct_parent_name" ~ compound_class_category
    )
  ) %>%
  arrange(WANA_ID, compound_class_category) %>%
  mutate(
    # WANA_ID as 4-digit text with leading zeros (1 -> "0001"), as in the other tables,
    # so that the tables can be joined by WANA_ID
    WANA_ID = sprintf("%04d", WANA_ID)
    ) %>%   
  select(WANA_ID, compound_class_category, compound_class) %>%
  mutate(
    source = "API-induced ClassyFire-predictions on basis of InChIKeys"
    ) %>%
  left_join(
    x10_WANA.Standards.Short, 
    by = "WANA_ID"
    ) %>%
  relocate(WANA_Standard, .after = WANA_ID) %>%
  filter(compound_class != "NA")

rm(x11e_WANA.Standards_API.ClassyFire_kingdom.bis.levelx, x11g_WANA.Standards_ClassyFire_direct.and.alternative.parents)


# ------------------------------------------------------------------------------
# (1d) Completion by parent classes (ClassyFire taxonomy, up to 9 levels)
# ------------------------------------------------------------------------------
# As for the SIRIUS CCs (steps 030, 050), so that both sources are comparable
x17a_taxonomic_tree <- fromJSON("input/tax_nodes.json")

x13_taxonomic_tree <- x17a_taxonomic_tree %>%
  select(compound_class = name, chemont_id, CHEMONT.ID_parent = parent_chemont_id) %>%
  left_join(
    x17a_taxonomic_tree %>% select(parent_compound.class = name, CHEMONT.ID = chemont_id),
    by = c("CHEMONT.ID_parent" = "CHEMONT.ID")
  ) %>%
  select(compound_class, parent_compound.class)

rm(x17a_taxonomic_tree)

x14_WANA.standards_compound.classes_whole.taxonomic.tree <- x12a_WANA.Standards_API.ClassyFire %>%
  relocate(compound_class, .after = WANA_Summenformel) %>%
  relocate(compound_class_category, .after = WANA_Summenformel) %>%
  left_join(x13_taxonomic_tree, by = "compound_class") %>%
  rename(parent_compound.class_up1 = parent_compound.class) %>%
  left_join(x13_taxonomic_tree, by = c("parent_compound.class_up1" = "compound_class")) %>%
  rename(parent_compound.class_up2 = parent_compound.class) %>%
  left_join(x13_taxonomic_tree, by = c("parent_compound.class_up2" = "compound_class")) %>%
  rename(parent_compound.class_up3 = parent_compound.class) %>%
  left_join(x13_taxonomic_tree, by = c("parent_compound.class_up3" = "compound_class")) %>%
  rename(parent_compound.class_up4 = parent_compound.class) %>%
  left_join(x13_taxonomic_tree, by = c("parent_compound.class_up4" = "compound_class")) %>%
  rename(parent_compound.class_up5 = parent_compound.class) %>%
  left_join(x13_taxonomic_tree, by = c("parent_compound.class_up5" = "compound_class")) %>%
  rename(parent_compound.class_up6 = parent_compound.class) %>%
  left_join(x13_taxonomic_tree, by = c("parent_compound.class_up6" = "compound_class")) %>%
  rename(parent_compound.class_up7 = parent_compound.class) %>%
  left_join(x13_taxonomic_tree, by = c("parent_compound.class_up7" = "compound_class")) %>%
  rename(parent_compound.class_up8 = parent_compound.class) %>%
  left_join(x13_taxonomic_tree, by = c("parent_compound.class_up8" = "compound_class")) %>%
  rename(parent_compound.class_up9 = parent_compound.class)

x15a_WANA.Standards_compound.classes_whole.taxonomic.tree <- x14_WANA.standards_compound.classes_whole.taxonomic.tree %>%
  select(WANA_ID : compound_class)

x15b_WANA.Standards_compound.classes_whole.taxonomic.tree <- x14_WANA.standards_compound.classes_whole.taxonomic.tree %>%
  select(-compound_class_category, -compound_class) %>%
  pivot_longer(
    parent_compound.class_up1 : parent_compound.class_up9,
    names_to = "compound_class_category",
    values_to = "compound_class"
  ) %>%
  mutate(compound_class_category = "parent.compound.class (added according to ClassyFire taxonomic tree)") %>%
  filter(compound_class != "NA") %>%
  distinct()

x16_WANA.Standards_compound.classes_whole.taxonomic.tree <- bind_rows(
  x15a_WANA.Standards_compound.classes_whole.taxonomic.tree,
  x15b_WANA.Standards_compound.classes_whole.taxonomic.tree
  ) %>%
  arrange(WANA_ID, compound_class) %>%
  # Parent classes already assigned by ClassyFire are not added twice
  group_by(WANA_ID, compound_class) %>%
  mutate(n = n()) %>%
  ungroup() %>%
  filter(!(compound_class_category == "parent.compound.class (added according to ClassyFire taxonomic tree)" & n > 1)) %>%
  select(-n) %>%
  mutate(source = "API-induced ClassyFire-predictions on basis of InChIKeys")

rm(
  x12a_WANA.Standards_API.ClassyFire, 
  x14_WANA.standards_compound.classes_whole.taxonomic.tree,
  x15a_WANA.Standards_compound.classes_whole.taxonomic.tree, 
  x15b_WANA.Standards_compound.classes_whole.taxonomic.tree
  )


# ==============================================================================
# (2) SIRIUS CCs of the reference standards: one peak per standard
# ==============================================================================
x21_SIRIUS.summaries_filter_elements_MassDeviation_whole.taxonomic.tree <- readRDS(
  "output/030_reference_standards/x07_SIRIUS.summaries_filter_elements_MassDeviation_whole.taxonomic.tree.rds"
) %>%
  filter(Sirius_masses == "erweiterter Datensatz, WANA.Standards") %>%
  mutate(
    n.compounds_detected.in.MZmine = n_distinct(MZMine_compound_db_identity.compound_name)
    ) %>%
  relocate(n.compounds_detected.in.MZmine)

# Standard mixture in which each standard is contained
x20_WANA.Standards_MixtureName <- x10_WANA.Standards_all.Infos %>%
  select(WANA_ID, Mix2022)


# ------------------------------------------------------------------------------
# (2a) Standards with several peaks (retention times): keep the peak detected in
#      the mixture that contains the standard
# ------------------------------------------------------------------------------
# Standards of the mixture "aromamine2022" are not listed in the standards table and drop out here.
x22a_SIRIUS.summaries_filter_elements_MassDeviation_whole.taxonomic.tree_pre <- x21_SIRIUS.summaries_filter_elements_MassDeviation_whole.taxonomic.tree %>%
  # WANA ID and name from the MZmine annotation, e.g. "1504_Perfluoropentanoic acid_peak_b"
  separate(
    MZMine_compound_db_identity.compound_name,
    sep = "_",
    into = c("WANA_ID", "compound_name"),
    remove = FALSE,
    extra = "merge"
  ) %>%
  rename(SIRIUS_ID = ID) %>%
  relocate(WANA_ID, .after = SIRIUS_ID) %>%
  relocate(compound_name, .after = Sirius_masses) %>%

  group_by(mode, WANA_ID) %>%
  mutate(n_tRs_per.mode_vorm.Filtern = n_distinct(rt)) %>%
  ungroup() %>%
  relocate(n_tRs_per.mode_vorm.Filtern) %>%

  mutate(WANA_ID = as.integer(WANA_ID)) %>%
  left_join(
    x20_WANA.Standards_MixtureName, 
    by = "WANA_ID"
    ) %>%
  rename(enthalten.in.Mix = Mix2022) %>%
  # Mixture names as in the MZmine output: "-digit" -> ".digit"
  mutate(
    enthalten.in.Mix = str_replace(enthalten.in.Mix, "-(\\d+)", ".\\1")
    ) %>%

  pivot_longer(
    poly2022.1 : oppest2022,
    names_to = "standard.sample.name",
    values_to = "standard_intensity"
  ) %>%
  arrange(WANA_ID, standard.sample.name) %>%
  mutate(n_WANA.IDs_vormFiltern = n_distinct(WANA_ID)) %>%
  relocate(n_WANA.IDs_vormFiltern) %>%

  filter(standard.sample.name == enthalten.in.Mix & standard_intensity != "NA") %>%

  mutate(
    n_WANA.IDs_nachmFiltern = n_distinct(WANA_ID),
    WANA.ID_vorhanden.nachmFiltern_FRAGE = "ja"
  ) %>%
  relocate(n_WANA.IDs_nachmFiltern, WANA.ID_vorhanden.nachmFiltern_FRAGE) %>%

  pivot_wider(
    names_from = standard.sample.name,
    values_from = standard_intensity,
    values_fill = 0
  ) %>%

  group_by(mode, WANA_ID) %>%
  mutate(n_tRs_per.mode_nach.Filtern = n_distinct(rt)) %>%
  ungroup() %>%
  relocate(n_tRs_per.mode_nach.Filtern)

x22a_SIRIUS.summaries_filter_elements_MassDeviation_whole.taxonomic.tree <- x22a_SIRIUS.summaries_filter_elements_MassDeviation_whole.taxonomic.tree_pre %>%
  select(-WANA.ID_vorhanden.nachmFiltern_FRAGE)


# ------------------------------------------------------------------------------
# (2b) Standards still with several peaks in their mixture: keep the more intense peak
# ------------------------------------------------------------------------------
x22b_Stoffe.mit.mehreren.tRs <- x22a_SIRIUS.summaries_filter_elements_MassDeviation_whole.taxonomic.tree %>%
  select(
    -n_WANA.IDs_vormFiltern,
    -n_WANA.IDs_nachmFiltern,
    -enthalten.in.Mix,
    -(Sirius_probability : I),
    -mz,
    -molecularFormula,
    -Sirius,
    -Sirius_masses,
    -(MZMine_compound_db_identity.compound_name : MZMine_adducts_group)
  ) %>%
  pivot_longer(
    phar2022.1 : nat2022,
    names_to = "sample.name",
    values_to = "standard_intensity"
  ) %>%
  filter(n_tRs_per.mode_nach.Filtern > 1 & standard_intensity > 0) %>%
  group_by(compound_name, sample.name, rt) %>%
  reframe(
    WANA_ID = unique(WANA_ID),
    mode = unique(mode),
    standard_intensity = unique(standard_intensity)
  ) %>%
  ungroup() %>%
  arrange(WANA_ID)

# Less intense peak of each of these standards
x22c_diese.Stoffe.loeschen <- x22b_Stoffe.mit.mehreren.tRs %>%
  group_by(WANA_ID) %>%
  mutate(min_standard_intensity = min(standard_intensity)) %>%
  ungroup() %>%
  filter(min_standard_intensity == standard_intensity) %>%
  select(compound_name, rt) %>%
  mutate(loeschen.da.mehrere.tRs = "ja")

x22d_SIRIUS.summaries_filter_elements_MassDeviation_whole.taxonomic.tree <- x22a_SIRIUS.summaries_filter_elements_MassDeviation_whole.taxonomic.tree %>%
  left_join(x22c_diese.Stoffe.loeschen, by = c("compound_name", "rt")) %>%
  mutate(loeschen.da.mehrere.tRs = if_else(is.na(loeschen.da.mehrere.tRs), "-", loeschen.da.mehrere.tRs)) %>%
  filter(loeschen.da.mehrere.tRs != "ja") %>%
  select(
    -loeschen.da.mehrere.tRs,
    -n_tRs_per.mode_nach.Filtern,
    -n_tRs_per.mode_vorm.Filtern,
    -n_WANA.IDs_nachmFiltern,
    -n_WANA.IDs_vormFiltern,
    -enthalten.in.Mix,
    -n.compounds_detected.in.MZmine
  ) %>%
  # Peaks detected in both modes are both kept here
  group_by(WANA_ID) %>%
  mutate(n.modes_SIRIUS = n_distinct(mode)) %>%
  ungroup() %>%
  mutate(source = "SIRIUS predictions on basis of LC-HRMSMS data (erweiterter Datensatz)")

rm(x22b_Stoffe.mit.mehreren.tRs, x22c_diese.Stoffe.loeschen)


# ------------------------------------------------------------------------------
# (2c) Peaks removed after manual inspection (other adducts, in-source fragments, second peaks)
# ------------------------------------------------------------------------------
x22e_SIRIUS.summaries_filter_elements_MassDeviation_whole.taxonomic.tree <- x22d_SIRIUS.summaries_filter_elements_MassDeviation_whole.taxonomic.tree %>%
  filter(
    compound_name != "2,4-Dichlorophenoxyacetic acid_isf160",
    compound_name != "Triglyme_M+NH4",
    compound_name != "Etoposide_M+NH4",
    compound_name != "Etoposide_peak_b",
    compound_name != "Glycyrrhizin_M+NH4"
  )


# ------------------------------------------------------------------------------
# (2d) Standards detected in both modes: keep the mode with the higher intensity
# ------------------------------------------------------------------------------
x22f_SIRIUS.summaries_filter_elements_MassDeviation_whole.taxonomic.tree <- x22e_SIRIUS.summaries_filter_elements_MassDeviation_whole.taxonomic.tree %>%
  rowwise() %>%
  mutate(
    n.standards_compound.detected = sum(c_across(phar2022.1 : nat2022) > 0),
    max.Intensitaet = max(c_across(phar2022.1 : nat2022))
  ) %>%
  ungroup()

x22g_SIRIUS.summaries_filter_elements_MassDeviation_whole.taxonomic.tree <- x22f_SIRIUS.summaries_filter_elements_MassDeviation_whole.taxonomic.tree %>%
  group_by(WANA_ID) %>%
  mutate(
    max.Intensitaet_of.both.modi = max(max.Intensitaet),
    loeschen = if_else(n.modes_SIRIUS == 2 & max.Intensitaet < max.Intensitaet_of.both.modi, "ja", "nein"),
    x = MZMine_compound_db_identity.compound_name,
    y = mode
  ) %>%
  ungroup() %>%
  filter(loeschen != "ja") %>%
  select(-(max.Intensitaet : y))

rm(
  x21_SIRIUS.summaries_filter_elements_MassDeviation_whole.taxonomic.tree,
  x22d_SIRIUS.summaries_filter_elements_MassDeviation_whole.taxonomic.tree,
  x22e_SIRIUS.summaries_filter_elements_MassDeviation_whole.taxonomic.tree,
  x22f_SIRIUS.summaries_filter_elements_MassDeviation_whole.taxonomic.tree
  )


# ==============================================================================
# (3) Combination of ClassyFire and SIRIUS CCs; comparison per standard and CC
# ==============================================================================

# ------------------------------------------------------------------------------
# (3a) Standards with CCs from SIRIUS and/or ClassyFire
# ------------------------------------------------------------------------------
x23a_WANA.Standards_ClassyFire.UND.ODER.SIRIUS <- x22g_SIRIUS.summaries_filter_elements_MassDeviation_whole.taxonomic.tree %>%
  group_by(WANA_ID) %>%
  mutate(n.modes_SIRIUS = n_distinct(mode)) %>%   # now always 1
  ungroup() %>%
  select(
    source,
    SIRIUS_ID,
    WANA_ID,
    compound_name,
    mode,
    adduct,
    molecularFormula,
    n.modes_SIRIUS,
    compound_class_category,
    compound_class
  ) %>%
  mutate(WANA_ID = as.character(WANA_ID)) %>%
  bind_rows(x16_WANA.Standards_compound.classes_whole.taxonomic.tree) %>%
  mutate(WANA_ID = str_pad(WANA_ID, width = 4, pad = "0")) %>%
  select(-WANA_SMILES, -WANA_InChIKey, -WANA_Standard) %>%
  arrange(WANA_ID) %>%

  # Columns without meaning for ClassyFire rows
  mutate(
    mode = if_else(source == "API-induced ClassyFire-predictions on basis of InChIKeys", "-", mode),
    adduct = if_else(source == "API-induced ClassyFire-predictions on basis of InChIKeys", "-", adduct),
    n.modes_SIRIUS = if_else(source == "API-induced ClassyFire-predictions on basis of InChIKeys", 0, n.modes_SIRIUS),
    SIRIUS_ID = as.character(SIRIUS_ID),
    SIRIUS_ID = if_else(source == "API-induced ClassyFire-predictions on basis of InChIKeys", "-", SIRIUS_ID)
  ) %>%

  group_by(WANA_ID) %>%
  fill(compound_name, .direction = "downup") %>%
  ungroup() %>%

  relocate(WANA_Summenformel, .after = molecularFormula) %>%
  arrange(WANA_ID, source, compound_class) %>%
  rename(SIRIUS_Adduct = adduct) %>%

  filter(
    compound_class != "Chemical entities",                              # root of the taxonomy, not reported by SIRIUS
    compound_class_category != "x_ClassyFire.all.classifications",      # only in the SIRIUS output
    compound_class_category != "k_ClassyFire.most.specific.class",
    compound_class_category != "NPC"
  ) %>%

  # Same CC reported in several categories (e.g. class and direct parent): keep once
  distinct(WANA_ID, SIRIUS_ID, mode, SIRIUS_Adduct, source, compound_class, .keep_all = TRUE)


# ------------------------------------------------------------------------------
# (3b) Standards with CCs from SIRIUS AND ClassyFire (740 standards)
# ------------------------------------------------------------------------------
x23b_WANA.Standards_ClassyFire.UND.SIRIUS <- x23a_WANA.Standards_ClassyFire.UND.ODER.SIRIUS %>%
  group_by(WANA_ID) %>%
  mutate(
    Data.from.ClassyFire.AND.SIRIUS = if_else(
      n_distinct(source) == 1, 
      "no", 
      "yes")
    ) %>%
  ungroup() %>%
  filter(Data.from.ClassyFire.AND.SIRIUS == "yes") %>%
  select(-Data.from.ClassyFire.AND.SIRIUS) %>%

  group_by(source, compound_class) %>%
  mutate(
    n.modes_per.compound.class_per.source = n_distinct(mode),
    n.compound.class_per.source = n_distinct(WANA_ID)
  ) %>%
  ungroup() %>%

  mutate(n.compounds = n_distinct(WANA_ID)) %>%
  group_by(source) %>%
  mutate(
    compound_class_perc = n.compound.class_per.source * 100 / n.compounds
    ) %>%
  ungroup() %>%

  relocate(n.compound.class_per.source, .after = compound_class) %>%
  relocate(n.compounds, .after = n.compound.class_per.source) %>%
  relocate(compound_class_perc, .after = n.compounds) %>%
  relocate(n.modes_SIRIUS, .after = mode) %>%
  arrange(WANA_ID, source, compound_class_category, compound_class)


# ------------------------------------------------------------------------------
# (3c) Comparison per standard and CC: ClassyFire vs. SIRIUS (ESI+ / ESI-)
# ------------------------------------------------------------------------------
x26b3_WANA.Standards_Vgl.ALLE_Stoffklassen.Kategorien_pre <- x23b_WANA.Standards_ClassyFire.UND.SIRIUS %>%
  arrange(WANA_ID, mode) %>%
  select(WANA_ID, compound_name, compound_class, mode) %>%
  mutate(
    dummi = case_when(
      mode == "-" ~ "yes",
      mode == "ESIpos" ~ "yes",
      mode == "ESIneg" ~ "yes"
    )
  ) %>%
  pivot_wider(
    names_from = mode, 
    values_from = dummi, 
    values_fill = "no"
    ) %>%
  rename(ClassyFire = "-") %>%
  rename(SIRIUS_ESIneg = ESIneg) %>%
  rename(SIRIUS_ESIpos = ESIpos) %>%
  arrange(WANA_ID, compound_class) %>%
  group_by(WANA_ID, compound_class) %>%
  mutate(
    `ClassyFire = SIRIUS ESIpos` = if_else(ClassyFire == "yes" & SIRIUS_ESIpos == "yes", "yes", "no"),
    `ClassyFire = SIRIUS ESIneg` = if_else(ClassyFire == "yes" & SIRIUS_ESIneg == "yes", "yes", "no")
  )

x26b3_WANA.Standards_Vgl.ALLE_Stoffklassen.Kategorien <- x26b3_WANA.Standards_Vgl.ALLE_Stoffklassen.Kategorien_pre %>%
  group_by(WANA_ID) %>%
  mutate(
    n.modes_SIRIUS = case_when(
      sum(SIRIUS_ESIpos == "yes") > 0 & sum(SIRIUS_ESIneg == "yes") > 0 ~ 2,
      sum(SIRIUS_ESIpos == "yes") > 0 & sum(SIRIUS_ESIneg == "yes") == 0 ~ 1,
      sum(SIRIUS_ESIpos == "yes") == 0 & sum(SIRIUS_ESIneg == "yes") > 0 ~ 1,
      sum(SIRIUS_ESIpos == "yes") == 0 & sum(SIRIUS_ESIneg == "yes") == 0 ~ 0
    ),

    Uebereinstimmung_ClassyFire.und.SIRIUS.ESIpos_proz = sum(`ClassyFire = SIRIUS ESIpos` == "yes") * 100 / n(),
    Uebereinstimmung_ClassyFire.und.SIRIUS.ESIneg_proz = sum(`ClassyFire = SIRIUS ESIneg` == "yes") * 100 / n(),

    Besserer.Mode.in.SIRIUS_Basis.Uebereinstimmung.proz = case_when(
      Uebereinstimmung_ClassyFire.und.SIRIUS.ESIpos_proz > Uebereinstimmung_ClassyFire.und.SIRIUS.ESIneg_proz ~ "ESIpos",
      Uebereinstimmung_ClassyFire.und.SIRIUS.ESIpos_proz < Uebereinstimmung_ClassyFire.und.SIRIUS.ESIneg_proz ~ "ESIneg",
      Uebereinstimmung_ClassyFire.und.SIRIUS.ESIpos_proz == 0 & Uebereinstimmung_ClassyFire.und.SIRIUS.ESIneg_proz == 0 ~ "beide 0% Übereinstimmung",
      Uebereinstimmung_ClassyFire.und.SIRIUS.ESIpos_proz > 0 &
        Uebereinstimmung_ClassyFire.und.SIRIUS.ESIneg_proz > 0 &
        Uebereinstimmung_ClassyFire.und.SIRIUS.ESIpos_proz == Uebereinstimmung_ClassyFire.und.SIRIUS.ESIneg_proz
      ~ "beide Modi gleich gut"
    ),

    # Mode with more annotated CCs (each standard is now in one mode only)
    Besserer.Mode.in.SIRIUS_Basis.n.Stoffklassen = case_when(
      n.modes_SIRIUS == 2 & sum(SIRIUS_ESIpos == "yes") > sum(SIRIUS_ESIneg == "yes") ~ "ESIpos",
      n.modes_SIRIUS == 2 & sum(SIRIUS_ESIpos == "yes") < sum(SIRIUS_ESIneg == "yes") ~ "ESIneg",
      n.modes_SIRIUS == 2 & sum(SIRIUS_ESIpos == "yes") == sum(SIRIUS_ESIneg == "yes") ~ "beide Modi gleich gut",
      n.modes_SIRIUS == 1 & sum(SIRIUS_ESIpos == "yes") > 0 & sum(SIRIUS_ESIneg == "yes") == 0 ~ "ESIpos",
      n.modes_SIRIUS == 1 & sum(SIRIUS_ESIpos == "yes") == 0 & sum(SIRIUS_ESIneg == "yes") > 0 ~ "ESIneg"
    ),

    Qualitaet.Stoffklassenbestimmung_ESIpos = case_when(
      ClassyFire == "no"  & SIRIUS_ESIpos == "yes" ~ "False Positive by SIRIUS",
      ClassyFire == "no"  & SIRIUS_ESIpos == "no"  ~ "True Negative by SIRIUS -> SIRIUS und ClassyFire stimmen ueberein",
      ClassyFire == "yes" & SIRIUS_ESIpos == "no"  ~ "False Negative by SIRIUS",
      ClassyFire == "yes" & SIRIUS_ESIpos == "yes" ~ "True Positive by SIRIUS -> SIRIUS und ClassyFire stimmen ueberein"
    ),

    Qualitaet.Stoffklassenbestimmung_ESIneg = case_when(
      ClassyFire == "no"  & SIRIUS_ESIneg == "yes" ~ "False Positive by SIRIUS",
      ClassyFire == "no"  & SIRIUS_ESIneg == "no"  ~ "True Negative by SIRIUS -> SIRIUS und ClassyFire stimmen ueberein",
      ClassyFire == "yes" & SIRIUS_ESIneg == "no"  ~ "False Negative by SIRIUS",
      ClassyFire == "yes" & SIRIUS_ESIneg == "yes" ~ "True Positive by SIRIUS -> SIRIUS und ClassyFire stimmen ueberein"
    )
  ) %>%
  ungroup() %>%
  mutate(n_compounds = n_distinct(WANA_ID)) %>%
  relocate(n_compounds, .after = Besserer.Mode.in.SIRIUS_Basis.n.Stoffklassen) %>%
  select(-`ClassyFire = SIRIUS ESIpos`, -`ClassyFire = SIRIUS ESIneg`)

saveRDS(x26b3_WANA.Standards_Vgl.ALLE_Stoffklassen.Kategorien,
        file.path(out_dir, "x26b3_WANA.Standards_Vgl.ALLE_Stoffklassen.Kategorien.rds"))

rm(x26b3_WANA.Standards_Vgl.ALLE_Stoffklassen.Kategorien_pre)


# ------------------------------------------------------------------------------
# (3d) Table SI 1: the 740 standards with CCs from SIRIUS and ClassyFire
# ------------------------------------------------------------------------------
x10_WANA.Standards_all.Infos_ <- x10_WANA.Standards_all.Infos %>%
  mutate(WANA_ID = str_extract(Standard, "^\\d{1,4}"))

x27x_740.compounds.SI <- x26b3_WANA.Standards_Vgl.ALLE_Stoffklassen.Kategorien %>%
  left_join(
    x10_WANA.Standards_all.Infos_ %>% select(WANA_ID, compound_name_ = Name, CAS_RN, InChIKey, compound.class.level.1),
    by = "WANA_ID"
  ) %>%
  group_by(compound_name_) %>%
  summarize(
    WANA_ID = unique(WANA_ID),
    compound_name_ = unique(compound_name_),
    CAS_RN = unique(CAS_RN),
    InChIKey = unique(InChIKey),
    compound.class.level.1 = unique(compound.class.level.1)
  ) %>%
  ungroup() %>%
  select(-WANA_ID) %>%
  mutate(
    CAS_RN = str_remove(CAS_RN, "^CAS_RN:\\s*"),
    CAS_RN = if_else(CAS_RN == "0", "-", CAS_RN)
  ) %>%
  rename(
    'Compound name' = compound_name_,
    'Use category' = compound.class.level.1,
    'CAS number' = CAS_RN
  )

openxlsx::write.xlsx(x27x_740.compounds.SI, file.path(out_dir, "x27x_740.compounds.SI.xlsx"))


# ==============================================================================
# (4) Evaluation metrics per CC (ClassyFire = truth, SIRIUS = prediction)
# ==============================================================================
# ESI mode of each standard
mode <- x22g_SIRIUS.summaries_filter_elements_MassDeviation_whole.taxonomic.tree %>%
  group_by(WANA_ID) %>%
  summarise(mode = unique(mode)) %>%
  ungroup() %>%
  mutate(WANA_ID = str_pad(WANA_ID, width = 4, pad = "0")) %>%
  group_by(WANA_ID) %>%
  mutate(n = n()) %>%
  ungroup()


# ------------------------------------------------------------------------------
# (4a) Truth and prediction per standard and CC; rich CCs = >= 20 standards (Table SI 13)
# ------------------------------------------------------------------------------
x40_CCs_ESIpos <- x26b3_WANA.Standards_Vgl.ALLE_Stoffklassen.Kategorien %>%
  left_join(mode, by = "WANA_ID") %>%
  filter(mode == "ESIpos") %>%
  mutate(
    truth.ClassyFire = if_else(ClassyFire == "yes", 1, 0),
    pred.SIRIUS = if_else(SIRIUS_ESIpos == "yes", 1, 0),
    truth = factor(truth.ClassyFire, levels = c(0, 1)),
    pred  = factor(pred.SIRIUS, levels = c(0, 1))
  ) %>%
  group_by(compound_class) %>%
  mutate(
    n.compounds_with.this.CC = sum(truth.ClassyFire),
    rich.compound.class_FRAGE = if_else(n.compounds_with.this.CC >= 20, "yes", "no")
  ) %>%
  ungroup() %>%
  select(WANA_ID, compound_name, mode, compound_class, truth, pred, n.compounds_with.this.CC, rich.compound.class_FRAGE)

x40_CCs_ESIneg <- x26b3_WANA.Standards_Vgl.ALLE_Stoffklassen.Kategorien %>%
  left_join(mode, by = "WANA_ID") %>%
  filter(mode == "ESIneg") %>%
  mutate(
    truth.ClassyFire = if_else(ClassyFire == "yes", 1, 0),
    pred.SIRIUS = if_else(SIRIUS_ESIneg == "yes", 1, 0),
    truth = factor(truth.ClassyFire, levels = c(0, 1)),
    pred  = factor(pred.SIRIUS, levels = c(0, 1))
  ) %>%
  group_by(compound_class) %>%
  mutate(
    n.compounds_with.this.CC = sum(truth.ClassyFire),
    rich.compound.class_FRAGE = if_else(n.compounds_with.this.CC >= 20, "yes", "no")
  ) %>%
  ungroup() %>%
  select(WANA_ID, compound_name, mode, compound_class, truth, pred, n.compounds_with.this.CC, rich.compound.class_FRAGE)

# Table SI 13
x40a_CCs_xboth.ESI.modes_SI <- bind_rows(x40_CCs_ESIpos, x40_CCs_ESIneg) %>%
  mutate(
    rich.compound.class_FRAGE = if_else(rich.compound.class_FRAGE == "yes", "rich (n ≥ 20)", "sparse (n < 20)"),
    truth = if_else(truth == 1, "yes", "-"),
    pred = if_else(pred == 1, "yes", "-")
  ) %>%
  select(
    'Compound name' = compound_name,
    'ESI ionization mode' = mode,
    'ClassyFire compound class' = compound_class,
    'Annotated by ClassyFire (on basis of InChIKeys)' = truth,
    'Annotated by SIRIUS (on basis of LC-HRMSMS data)' = pred,
    'Number of compounds with CC' = n.compounds_with.this.CC,
    'Category of CC' = rich.compound.class_FRAGE
  )

openxlsx::write.xlsx(x40a_CCs_xboth.ESI.modes_SI, file.path(out_dir, "x40a_CCs_xboth.ESI.modes_SI.xlsx"))


# ------------------------------------------------------------------------------
# (4b) Full grid: every standard x every CC of its mode (needed for true negatives)
# ------------------------------------------------------------------------------
x40c_CCs_ESIpos_full_grid_FINAL <- tidyr::expand_grid(
  x40_CCs_ESIpos %>% distinct(compound_class),
  x40_CCs_ESIpos %>% distinct(WANA_ID, compound_name, mode)
  ) %>%
  arrange(mode, WANA_ID, compound_class) %>%
  left_join(
    x40_CCs_ESIpos %>% select(WANA_ID, mode, compound_class, truth, pred),
    by = c("WANA_ID", "mode", "compound_class")
    ) %>%
  mutate(
    truth = dplyr::if_else(is.na(truth), factor(0, levels = c(0, 1)), truth),
    pred  = dplyr::if_else(is.na(pred),  factor(0, levels = c(0, 1)), pred)
  ) %>%
  group_by(mode, compound_class) %>%
  mutate(
    n.compounds_with.this.CC = sum(truth == 1),   # 0 for CCs only predicted (false positives)
    rich.compound.class_FRAGE = if_else(n.compounds_with.this.CC >= 20, "yes, rich CC", "no, sparse CC")
  ) %>%
  ungroup()

x40c_CCs_ESIneg_full_grid_FINAL <- tidyr::expand_grid(
  x40_CCs_ESIneg %>% distinct(compound_class),
  x40_CCs_ESIneg %>% distinct(WANA_ID, compound_name, mode)
  ) %>%
  arrange(mode, WANA_ID, compound_class) %>%
  left_join(
    x40_CCs_ESIneg %>% select(WANA_ID, mode, compound_class, truth, pred),
    by = c("WANA_ID", "mode", "compound_class")
    ) %>%
  mutate(
    truth = dplyr::if_else(is.na(truth), factor(0, levels = c(0, 1)), truth),
    pred  = dplyr::if_else(is.na(pred),  factor(0, levels = c(0, 1)), pred)
  ) %>%
  group_by(mode, compound_class) %>%
  mutate(
    n.compounds_with.this.CC = sum(truth == 1),
    rich.compound.class_FRAGE = if_else(
      n.compounds_with.this.CC >= 20, 
      "yes, rich CC", 
      "no, sparse CC"
      )
  ) %>%
  ungroup()


# ------------------------------------------------------------------------------
# (4c) Metrics per CC and mode (Table SI 14)
# ------------------------------------------------------------------------------
x41_evaluation.metrics.per.CC_ESIpos <- x40c_CCs_ESIpos_full_grid_FINAL %>%
  group_by(compound_class) %>%
  summarise(
    n.compounds_with.this.CC = unique(n.compounds_with.this.CC),
    rich.compound.class_FRAGE = unique(rich.compound.class_FRAGE),
    TP = sum(truth == 1 & pred == 1),
    TN = sum(truth == 0 & pred == 0),
    FP = sum(truth == 0 & pred == 1),
    FN = sum(truth == 1 & pred == 0),
    accuracy  = if_else((TP + TN + FP + FN) == 0, NA_real_, (TP + TN) / (TP + TN + FP + FN)),
    precision = if_else((TP + FP) == 0, NA_real_, TP / (TP + FP)),
    recall    = if_else((TP + FN) == 0, NA_real_, TP / (TP + FN)),
    f1        = if_else((precision + recall) == 0, NA_real_, 2 * precision * recall / (precision + recall)),
    mcc = {
      # numeric to avoid integer overflow
      TPn <- as.numeric(TP); TNn <- as.numeric(TN); FPn <- as.numeric(FP); FNn <- as.numeric(FN)
      num <- TPn * TNn - FPn * FNn
      den <- sqrt((TPn + FPn) * (TPn + FNn) * (TNn + FPn) * (TNn + FNn))
      if_else(den == 0, NA_real_, num / den)
    }
  ) %>%
  ungroup() %>%
  arrange(desc(mcc)) %>%
  mutate(mode = "ESIpos") %>%
  relocate(mode)

x41_evaluation.metrics.per.CC_ESIneg <- x40c_CCs_ESIneg_full_grid_FINAL %>%
  group_by(compound_class) %>%
  summarise(
    n.compounds_with.this.CC = unique(n.compounds_with.this.CC),
    rich.compound.class_FRAGE = unique(rich.compound.class_FRAGE),
    TP = sum(truth == 1 & pred == 1),
    TN = sum(truth == 0 & pred == 0),
    FP = sum(truth == 0 & pred == 1),
    FN = sum(truth == 1 & pred == 0),
    accuracy  = if_else((TP + TN + FP + FN) == 0, NA_real_, (TP + TN) / (TP + TN + FP + FN)),
    precision = if_else((TP + FP) == 0, NA_real_, TP / (TP + FP)),
    recall    = if_else((TP + FN) == 0, NA_real_, TP / (TP + FN)),
    f1        = if_else((precision + recall) == 0, NA_real_, 2 * precision * recall / (precision + recall)),
    mcc = {
      TPn <- as.numeric(TP); TNn <- as.numeric(TN); FPn <- as.numeric(FP); FNn <- as.numeric(FN)
      num <- TPn * TNn - FPn * FNn
      den <- sqrt((TPn + FPn) * (TPn + FNn) * (TNn + FPn) * (TNn + FNn))
      if_else(den == 0, NA_real_, num / den)
    }
  ) %>%
  ungroup() %>%
  arrange(desc(mcc)) %>%
  mutate(mode = "ESIneg") %>%
  relocate(mode)

x41_evaluation.metrics.per.CC_both.modes <- bind_rows(
  x41_evaluation.metrics.per.CC_ESIpos,
  x41_evaluation.metrics.per.CC_ESIneg
  ) %>%
  mutate(
    n_compound.classes_both.modes = n_distinct(compound_class)
    ) %>%
  group_by(mode) %>%
  mutate(
    n_compound.classes_per.mode = n_distinct(compound_class)
    ) %>%
  ungroup()

# Table SI 14
x41_evaluation.metrics.per.CC_both.modes_SI <- x41_evaluation.metrics.per.CC_both.modes %>%
  mutate(
    rich.compound.class_FRAGE = if_else(
      rich.compound.class_FRAGE == "no, 
      sparse CC", 
      "no", 
      "yes")
    ) %>%
  arrange(mode, desc(rich.compound.class_FRAGE), desc(mcc)) %>%
  select(
    'Ionization mode' = mode,
    'Compound class' = compound_class,
    Accuracy = accuracy,
    Precision = precision,
    Recall = recall,
    MCC = mcc,
    'Class Size (n Compounds)' = n.compounds_with.this.CC,
    'Rich CC (≥ 20 compounds)' = rich.compound.class_FRAGE,
    'n (TP)' = TP,
    'n (TN)' = TN,
    'n (FP)' = FP,
    'n (FN)' = FN
  )

openxlsx::write.xlsx(x41_evaluation.metrics.per.CC_both.modes_SI, file.path(out_dir, "x41_evaluation.metrics.per.CC_both.modes_SI.xlsx"))


# ------------------------------------------------------------------------------
# (4d) Figure 2 and part of Figure 1: histograms of MCC, precision and recall per CC
# ------------------------------------------------------------------------------
# Figure 2
x41_evaluation.metrics.per.CC_both.modes_FIGURE <- x41_evaluation.metrics.per.CC_both.modes %>%
  pivot_longer(
    cols = c(mcc, precision, recall), 
    names_to = "metric", 
    values_to = "value"
    ) %>%
  mutate(
    metric = factor(metric, levels = c("mcc", "precision", "recall"), labels = c("MCC", "Precision", "Recall")),
    mode = factor(mode, levels = c("ESIpos", "ESIneg")),
    mode = if_else(mode == "ESIpos", "ESI+", "ESI-")
  ) %>%
  
  ggplot(
    aes(
      x = value, 
      fill = mode, 
      color = mode)
    ) +
  geom_histogram(
    position = "identity", 
    alpha = 0.4, 
    binwidth = 0.1, 
    boundary = 0) +
  scale_fill_manual(
    values = c(
      "ESI+" = "red", 
      "ESI-" = "black")
    ) +
  scale_color_manual(
    values = c(
      "ESI+" = "red", 
      "ESI-" = "black")
    ) +
  facet_grid(
    mode ~ metric, 
    scales = "free"
    ) +
  scale_x_continuous(
    limits = c(0, 1.0),
    breaks = seq(0, 1.0, by = 0.2),
    labels = scales::number_format(accuracy = 0.1)
  ) +
  labs(
    x = "Metric value",
    y = "Number of CCs",
    fill = "Ionization Mode",
    color = "Ionization Mode"
  ) +
  theme(
    axis.text = element_text(size = 14),
    axis.title = element_text(size = 16, face = "bold"),
    plot.title = element_text(size = 12),
    axis.text.x = element_text(angle = 0, size = 16, vjust = 0.5, hjust = 0.5),
    axis.text.y = element_text(size = 18),
    axis.title.x = element_text(size = 26),
    axis.title.y = element_text(size = 26),
    strip.text = element_text(size = 22),
    strip.text.y = element_blank(),
    strip.background.y = element_blank(),
    legend.title = element_text(size = 22),
    legend.text = element_text(size = 18)
  )

jpeg(file.path(out_dir, "x41_evaluation.metrics.per.CC_both.modes_FIGURE.jpg"),
     width = 2400 * 2, height = 2000 * 1, res = 320, quality = 20)
print(x41_evaluation.metrics.per.CC_both.modes_FIGURE)
dev.off()

# Part of Figure 1 (study scheme): ESI- only, precision and recall
x41_evaluation.metrics.per.CC_both.modes_FIGURE_SHORT <- x41_evaluation.metrics.per.CC_both.modes %>%
  pivot_longer(
    cols = c(mcc, precision, recall), 
    names_to = "metric", 
    values_to = "value"
    ) %>%
  mutate(
    metric = factor(
      metric, 
      levels = c("mcc", "precision", "recall"), 
      labels = c("MCC", "Precision", "Recall")
      ),
    mode = factor(
      mode, 
      levels = c("ESIpos", "ESIneg")
      )
  ) %>%
  filter(mode == "ESIneg", metric != "MCC") %>%
  
  ggplot(
    aes(
      x = value, 
      fill = mode, 
      color = mode)
    ) +
  geom_histogram(
    position = "identity", 
    alpha = 0.4, 
    binwidth = 0.1, 
    boundary = 0
    ) +
  scale_fill_manual(
    values = c(
      "ESIpos" = "red", 
      "ESIneg" = "black"
      )
    ) +
  scale_color_manual(
    values = c(
      "ESIpos" = "red", 
      "ESIneg" = "black"
      )
    ) +
  facet_grid(
    . ~ metric, 
    scales = "free"
    ) +
  scale_x_continuous(
    limits = c(0, 1.0),
    breaks = seq(0, 1.0, by = 0.2),
    labels = scales::number_format(accuracy = 0.1)
  ) +
  labs(
    x = "",
    y = "Number of CCs",
    fill = "Ionization Mode",
    color = "Ionization Mode"
  ) +
  theme(
    axis.text = element_text(size = 14),
    axis.title = element_text(size = 16, face = "bold"),
    plot.title = element_text(size = 12),
    axis.text.x = element_text(angle = 0, size = 28, vjust = 0.5, hjust = 0.5),
    axis.text.y = element_text(size = 24),
    axis.title.x = element_text(size = 26),
    axis.title.y = element_text(size = 46),
    strip.text = element_text(size = 58),
    strip.text.y = element_blank(),
    strip.background.y = element_blank(),
    legend.title = element_text(size = 22),
    legend.text = element_text(size = 18),
    legend.position = "none"
  )

jpeg(file.path(out_dir, "x41_evaluation.metrics.per.CC_both.modes_FIGURE_SHORT.jpg"),
     width = 2400 * 1.8, height = 2000 * 1, res = 320, quality = 20)
print(x41_evaluation.metrics.per.CC_both.modes_FIGURE_SHORT)
dev.off()


# ------------------------------------------------------------------------------
# (4e) Table 1: top 10 and bottom 10 rich CCs by MCC per mode
# ------------------------------------------------------------------------------
threshold_ranking <- 10

x41_evaluation.metrics.per.CC_both.modes_SI_top.bottom.MCC.rich.CCs <- x41_evaluation.metrics.per.CC_both.modes %>%
  mutate(
    rich.compound.class_FRAGE = if_else(
      rich.compound.class_FRAGE == "no, 
      sparse CC", 
      "no", 
      "yes")
    ) %>%
  filter(rich.compound.class_FRAGE == "yes") %>%

  # "Organic compounds" and "Hydrocarbon derivatives" (MCC not defined) are ranked first, then shown without MCC
  mutate(
    mcc = case_when(
      compound_class == "Organic compounds" ~ 10,
      compound_class == "Hydrocarbon derivatives" ~ 9,
      TRUE ~ mcc
    )
  ) %>%
  arrange(mode, desc(rich.compound.class_FRAGE), desc(mcc)) %>%
  mutate(
    mcc = case_when(
      compound_class == "Organic compounds" ~ NA_real_,
      compound_class == "Hydrocarbon derivatives" ~ NA_real_,
      TRUE ~ mcc
    )
  ) %>%

  group_by(mode) %>%
  mutate(
    rank = row_number(),
    max_rank = max(row_number())
  ) %>%
  ungroup() %>%
  
  relocate(rank) %>%
  filter(rank <= threshold_ranking | rank >= max_rank - threshold_ranking) %>%
  mutate(
    Group = if_else(
      rank <= threshold_ranking, 
      "Top 10", 
      "Bottom 10")
    ) %>%
  arrange(desc(Group), rank) %>%

  mutate(
    across(c(mcc, precision, recall), ~ round(.x, 3)),
    across(c(mcc, precision, recall), ~ as.character(.x)),
    across(c(mcc, precision, recall), ~ tidyr::replace_na(.x, "-"))
  ) %>%
  
  select(
    Group,
    'Compound class' = compound_class,
    'Class Size (n Compounds)' = n.compounds_with.this.CC,
    'Mode' = mode,
    MCC = mcc,
    Precision = precision,
    Recall = recall,
    'n (TP)' = TP,
    'n (TN)' = TN,
    'n (FP)' = FP,
    'n (FN)' = FN
  )

openxlsx::write.xlsx(x41_evaluation.metrics.per.CC_both.modes_SI_top.bottom.MCC.rich.CCs,
                     file.path(out_dir, "x41_evaluation.metrics.per.CC_both.modes_SI_top.bottom.MCC.rich.CCs.xlsx"))


# ------------------------------------------------------------------------------
# (4f) Macro and micro averages; comparison with Duehrkop et al. (Table SI 15)
# ------------------------------------------------------------------------------
# Macro average = mean over CCs ("performance on an average CC")
x42a_macro_on.rich.CCs <- x41_evaluation.metrics.per.CC_both.modes %>%
  filter(rich.compound.class_FRAGE == "yes, rich CC") %>%
  group_by(mode) %>%
  summarise(
    macro_accuracy  = mean(accuracy,  na.rm = TRUE),
    macro_precision = mean(precision, na.rm = TRUE),
    macro_recall    = mean(recall,    na.rm = TRUE),
    macro_f1        = mean(f1,        na.rm = TRUE),
    macro_mcc       = mean(mcc,       na.rm = TRUE)
  ) %>%
  pivot_longer(
    2 : last_col(), 
    names_to = "evaluation metric", 
    values_to = "value"
    ) %>%
  mutate(x = "macro on rich CCs")

x42a_macro_on.ALL.CCs <- x41_evaluation.metrics.per.CC_both.modes %>%
  group_by(mode) %>%
  summarise(
    macro_accuracy  = mean(accuracy,  na.rm = TRUE),
    macro_precision = mean(precision, na.rm = TRUE),
    macro_recall    = mean(recall,    na.rm = TRUE),
    macro_f1        = mean(f1,        na.rm = TRUE),
    macro_mcc       = mean(mcc,       na.rm = TRUE)
  ) %>%
  pivot_longer(
    2 : last_col(), 
    names_to = "evaluation metric", 
    values_to = "value"
    ) %>%
  mutate(x = "macro on ALL CCs")

# Micro average = from the summed TP, TN, FP, FN over all CCs (larger CCs weigh more)
x42b_micro_on.sparse.CCs <- bind_rows(
  x40c_CCs_ESIpos_full_grid_FINAL,
  x40c_CCs_ESIneg_full_grid_FINAL
  ) %>%
  filter(rich.compound.class_FRAGE == "no, sparse CC") %>%
  group_by(mode, compound_class) %>%
  summarise(
    TP = sum(truth == 1 & pred == 1),
    TN = sum(truth == 0 & pred == 0),
    FP = sum(truth == 0 & pred == 1),
    FN = sum(truth == 1 & pred == 0),
  ) %>%
  ungroup() %>% 
  
  group_by(mode) %>%
  summarise(
    sum_TP = sum(TP),
    sum_TN = sum(TN),
    sum_FP = sum(FP),
    sum_FN = sum(FN),
    micro_precision = sum_TP / (sum_TP + sum_FP),
    micro_recall    = sum_TP / (sum_TP + sum_FN),
    micro_f1        = 2 * micro_precision * micro_recall / (micro_precision + micro_recall),
    micro_mcc = {
      TPn <- as.numeric(sum_TP); TNn <- as.numeric(sum_TN); FPn <- as.numeric(sum_FP); FNn <- as.numeric(sum_FN)
      num <- TPn * TNn - FPn * FNn
      den <- sqrt((TPn + FPn) * (TPn + FNn) * (TNn + FPn) * (TNn + FNn))
      ifelse(den == 0, NA_real_, num / den)
    }
  ) %>%
  select(-(sum_TP : sum_FN)) %>%
  pivot_longer(
    2 : last_col(),
    names_to = "evaluation metric",
    values_to = "value"
    ) %>%
  mutate(
    value = round(value, 4)
    ) %>%
  relocate(mode, .after = value) %>%
  mutate(x = "micro on sparse CCs")

x42c_micro.and.macro.metrics <- bind_rows(
  x42a_macro_on.ALL.CCs,
  x42a_macro_on.rich.CCs,
  x42b_micro_on.sparse.CCs
  ) %>%
  mutate(value = round(value, 3)) %>%
  arrange(x, mode) %>%
  rename(evaluation_metric = 'evaluation metric')

# Results of Duehrkop et al. ("Systematic classification of unknown metabolites using
# high-resolution fragmentation mass spectra"), transcribed manually
x43_von.duerkop.et.al <- read.csv(
  file.path(in_dir, "von.duerkop.et.al.csv"),
  sep = ";", dec = ".", header = TRUE
)

# Table SI 15
x42d_micro.and.macro.metrics <- x42c_micro.and.macro.metrics %>%
  mutate(
    'Macro / Micro' = case_when(
      str_detect(evaluation_metric, "macro") ~ "macro",
      str_detect(evaluation_metric, "micro") ~ "micro"
    ),
    CCs.considered = case_when(
      str_detect(x, "ALL") ~ "all CCs",
      str_detect(x, "sparse") ~ "sparse CCs",
      str_detect(x, "rich") ~ "rich CCs"
    ),
    evaluation_metric = case_when(
      str_detect(evaluation_metric, "mcc") ~ "MCC",
      str_detect(evaluation_metric, "accuracy") ~ "Accuracy",
      str_detect(evaluation_metric, "precision") ~ "Precision",
      str_detect(evaluation_metric, "recall") ~ "Recall",
      str_detect(evaluation_metric, "f1") ~ "F1"
    )
  ) %>%
  select(evaluation_metric, 'Macro / Micro', CCs.considered, mode, value) %>%
  arrange(evaluation_metric, 'Macro / Micro', CCs.considered) %>%
  pivot_wider(
    names_from = mode, 
    values_from = value, 
    values_fill = 0
    ) %>%
  filter(
    evaluation_metric != "F1",
    !(evaluation_metric == "Accuracy" & CCs.considered == "rich CCs"),
    !(evaluation_metric == "MCC" & CCs.considered == "all CCs"),
    !(evaluation_metric == "Precision" & CCs.considered == "all CCs"),
    !(evaluation_metric == "Recall" & CCs.considered == "all CCs")
  ) %>%
  mutate('Both ESI modes' = 0.5 * (ESIpos + ESIneg)) %>%
  rename('CCs considered' = CCs.considered) %>%
  rename('Evaluation metric' = evaluation_metric) %>%
  left_join(
    x43_von.duerkop.et.al,
    by = c(
      "Evaluation metric" = "Evaluation.Metric",
      "Macro / Micro" = "Macro.Micro",
      'CCs considered' = "CCs.considered"
    )
  )

openxlsx::write.xlsx(x42d_micro.and.macro.metrics, file.path(out_dir, "x42d_micro.and.macro.metrics.xlsx"))

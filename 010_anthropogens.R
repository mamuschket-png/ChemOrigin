# ==============================================================================
# 010 Compounds of anthropogenic origin
#
# Compound classes (CCs) of the compounds of anthropogenic origin (training data,
# class "anthropogenic"; NORMAN SusDat), assigned by ClassyFire from their
# MS-ready InChIKeys:
#   (1) list of anthropogenic compounds; compound IDs and monoisotopic masses
#   (2) ClassyFire CCs (saved API responses): hierarchy levels, most specific
#       class, direct parent, alternative parents
#   (3) completion by parent classes (ClassyFire taxonomy)
#
# Inputs
#   input/010_anthropogens/Anthropogenic compounds_from susdat_241119 CSV.csv
#   precomputed/010_anthropogens/classyfire_results.rds   ClassyFire API responses
#   input/tax_nodes.json                                   ClassyFire taxonomy
#
# Output
#   output/010_anthropogens/a09_anthropogens_compound.classes_whole.taxonomic.tree.rds
#   (input of 070_data_compilation.R)
#
# Run from the repository root (working directory = repository root).
# ==============================================================================

library(tidyverse)
library(jsonlite)   # fromJSON()

in_dir  <- "input/010_anthropogens"
out_dir <- "output/010_anthropogens"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)


# ==============================================================================
# (1) Compounds of anthropogenic origin (NORMAN SusDat)
# ==============================================================================
a01_List_anthropogens <- read.csv(
  file.path(in_dir, "Anthropogenic compounds_from susdat_241119 CSV.csv"),
  sep = ";", 
  dec = ".", 
  header = TRUE
  )

# Compound ID from the NORMAN SusDat ID, e.g. "Norman.SusDat.ID_NS00000001"
a01_List_anthropogens_Short2 <- a01_List_anthropogens %>%
  select(ID = Norman_SusDat_ID, Msready_inchikey) %>%
  mutate(
    dummi = "Norman.SusDat.ID",
    Data = "compound.of.anthropogenic.origin"
  ) %>%
  unite(dummi, ID, col = "ID", sep = "_") %>%
  relocate(Data, .after = ID)

# Monoisotopic mass (missing value of NS00050913 added; one mass per SusDat ID) and MS-ready SMILES
a01_List_anthropogens_masses <- a01_List_anthropogens %>%
  select(Norman_SusDat_ID, Msready_inchikey, Monoiso_Mass, Msready_SMILES) %>%
  mutate(
    Monoiso_Mass = as.double(Monoiso_Mass),
    Monoiso_Mass = if_else(Norman_SusDat_ID == "NS00050913", 495.998696, Monoiso_Mass)
  ) %>%
  group_by(Norman_SusDat_ID) %>%
  mutate(Monoiso_Mass = max(Monoiso_Mass)) %>%
  ungroup() %>%
  select(-Norman_SusDat_ID)


# ==============================================================================
# (2) ClassyFire CCs
# ==============================================================================
# ClassyFire was queried via its API (R package classyfireR, get_classification())
# with the MS-ready InChIKeys; the query took several days. By default, the saved
# responses are loaded. With RUN_CLASSYFIRE <- TRUE, the API is queried again
# (requires classyfireR and an available ClassyFire web service); the responses
# are then saved to and read from out_dir instead.
RUN_CLASSYFIRE <- FALSE

classyfire_file <- if (RUN_CLASSYFIRE) {
  file.path(out_dir, "classyfire_results.rds")
} else {
  "precomputed/010_anthropogens/classyfire_results.rds"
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

  for (compound_id in unique(a01_List_anthropogens_Short2$Msready_inchikey)) {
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

results_list <- readRDS(classyfire_file)


# ------------------------------------------------------------------------------
# (2a) Hierarchy levels (kingdom ... level 11) and most specific class
# ------------------------------------------------------------------------------
extract_info <- function(compound, compound_id) {
  all_levels <- c("kingdom", "superclass", "class", "subclass", "level 5", "level 6", "level 7",
                  "level 8", "level 9", "level 10", "level 11")

  source    <- if (!is.null(compound@meta$source)) compound@meta$source else NA
  timestamp <- if (!is.null(compound@meta$timestamp)) compound@meta$timestamp else NA

  classification_tibble <- compound@classification

  if (is.null(classification_tibble) || nrow(classification_tibble) == 0 ||
      !all(c("Level", "Classification") %in% colnames(classification_tibble))) {
    # No classification: one row with NA for all levels
    classification_wide <- data.frame(matrix(NA, nrow = 1, ncol = length(all_levels)))
    names(classification_wide) <- all_levels
  } else {
    classification_wide <- classification_tibble %>%
      select(Level, Classification) %>%
      pivot_wider(names_from = Level, values_from = Classification, values_fill = NA)

    # Same columns in the same order for all compounds
    for (level in all_levels) {
      if (!level %in% names(classification_wide)) {
        classification_wide[[level]] <- NA
      }
    }
    classification_wide <- classification_wide[all_levels]
  }

  result <- data.frame(ID = compound_id, Source = source, Timestamp = timestamp, stringsAsFactors = FALSE)
  cbind(result, classification_wide)
}

compound_list <- lapply(names(results_list), function(compound_id) {
  tryCatch(
    extract_info(results_list[[compound_id]], compound_id),
    error = function(e) {
      message(paste("Error processing compound:", compound_id, ":", e$message))
      return(NULL)
    }
  )
})

a02_ClassyFire_kingdom.bis.levelx <- do.call(rbind, compound_list[!sapply(compound_list, is.null)]) %>%
  select(
    Msready_inchikey = ID,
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

rm(compound_list)

a03_ClassyFire_kingdom.bis.levelx_pre.1 <- a02_ClassyFire_kingdom.bis.levelx %>%
  pivot_longer(
    a0_ClassyFire.kingdom : d7_ClassyFire.level.11,
    names_to = "compound_class_category",
    values_to = "compound_class"
  ) %>%
  left_join(
    a01_List_anthropogens_Short2, 
    by = "Msready_inchikey"
    ) %>%
  relocate(Data, ID)

# Most specific class = last non-missing level
a03_ClassyFire_kingdom.bis.levelx_pre.2 <- a03_ClassyFire_kingdom.bis.levelx_pre.1 %>%
  group_by(ID) %>%
  reframe(
    k_ClassyFire.most.specific.class = last(na.omit(compound_class)),
    Msready_inchikey = unique(Msready_inchikey),
    Data = unique(Data)
  ) %>%
  ungroup() %>%
  rename(compound_class = k_ClassyFire.most.specific.class) %>%
  mutate(compound_class_category = "k_ClassyFire.most.specific.class")

a03_ClassyFire_kingdom.bis.levelx <- bind_rows(
  a03_ClassyFire_kingdom.bis.levelx_pre.1,
  a03_ClassyFire_kingdom.bis.levelx_pre.2
  ) %>%
  arrange(ID, compound_class_category)

rm(a02_ClassyFire_kingdom.bis.levelx, a03_ClassyFire_kingdom.bis.levelx_pre.1, a03_ClassyFire_kingdom.bis.levelx_pre.2)


# ------------------------------------------------------------------------------
# (2b) Direct parent and alternative parents
# ------------------------------------------------------------------------------
# One direct parent per compound (NA if missing)
a04a_ClassyFire_direct.parent <- tibble(
  name = names(results_list),
  direct_parent_name = map_chr(results_list, ~ {
    if (!is.null(.x@direct_parent[["name"]])) .x@direct_parent[["name"]] else NA
  })
)

# Varying number of alternative parents: one column each; one row also for compounds without
a04b_ClassyFire_alternative.parents <- tibble(
  name = names(results_list)
) %>%
  bind_cols(map_dfr(results_list, ~ {
    alternative_names <- .x@alternative_parents[["name"]]
    if (length(alternative_names) == 0) {
      tibble(alternative_parent_name_1 = NA_character_)
    } else {
      tibble(!!!setNames(as.list(alternative_names), paste0("alternative_parent_name_", seq_along(alternative_names))))
    }
  }))

a04c_ClassyFire_direct.and.alternative.parents <- a04b_ClassyFire_alternative.parents %>%
  left_join(a04a_ClassyFire_direct.parent, by = "name") %>%
  pivot_longer(
    alternative_parent_name_1 : direct_parent_name,
    names_to = "compound_class_category",
    values_to = "compound_class"
  ) %>%
  filter(compound_class != "NA") %>%
  rename(Msready_inchikey = name) %>%
  left_join(a01_List_anthropogens_Short2, by = "Msready_inchikey")

rm(a04a_ClassyFire_direct.parent, a04b_ClassyFire_alternative.parents)

# All ClassyFire CCs: hierarchy levels, direct parent, alternative parents
a04d_ALL.Infos_API.ClassyFire <- bind_rows(
  a03_ClassyFire_kingdom.bis.levelx,
  a04c_ClassyFire_direct.and.alternative.parents
) %>%
  mutate(
    compound_class_category = str_replace(compound_class_category, "^alternative_parent_name", "y_alternative_parent_name"),
    compound_class_category = case_when(
      compound_class_category == "direct_parent_name" ~ "x_direct_parent_name",
      compound_class_category != "direct_parent_name" ~ compound_class_category
    )
  ) %>%
  arrange(ID, compound_class_category)

rm(a03_ClassyFire_kingdom.bis.levelx, a04c_ClassyFire_direct.and.alternative.parents)


# ==============================================================================
# (3) Completion by parent classes (ClassyFire taxonomy, up to 9 levels)
# ==============================================================================
x17a_taxonomic_tree <- fromJSON("input/tax_nodes.json")

a05_taxonomic_tree <- x17a_taxonomic_tree %>%
  select(compound_class = name, chemont_id, CHEMONT.ID_parent = parent_chemont_id) %>%
  left_join(
    x17a_taxonomic_tree %>% select(parent_compound.class = name, CHEMONT.ID = chemont_id),
    by = c("CHEMONT.ID_parent" = "CHEMONT.ID")
  ) %>%
  select(compound_class, parent_compound.class)

rm(x17a_taxonomic_tree)

a07_anthropogens_compound.classes_whole.taxonomic.tree <- a04d_ALL.Infos_API.ClassyFire %>%
  left_join(a05_taxonomic_tree, by = "compound_class") %>%
  rename(parent_compound.class_up1 = parent_compound.class) %>%
  left_join(a05_taxonomic_tree, by = c("parent_compound.class_up1" = "compound_class")) %>%
  rename(parent_compound.class_up2 = parent_compound.class) %>%
  left_join(a05_taxonomic_tree, by = c("parent_compound.class_up2" = "compound_class")) %>%
  rename(parent_compound.class_up3 = parent_compound.class) %>%
  left_join(a05_taxonomic_tree, by = c("parent_compound.class_up3" = "compound_class")) %>%
  rename(parent_compound.class_up4 = parent_compound.class) %>%
  left_join(a05_taxonomic_tree, by = c("parent_compound.class_up4" = "compound_class")) %>%
  rename(parent_compound.class_up5 = parent_compound.class) %>%
  left_join(a05_taxonomic_tree, by = c("parent_compound.class_up5" = "compound_class")) %>%
  rename(parent_compound.class_up6 = parent_compound.class) %>%
  left_join(a05_taxonomic_tree, by = c("parent_compound.class_up6" = "compound_class")) %>%
  rename(parent_compound.class_up7 = parent_compound.class) %>%
  left_join(a05_taxonomic_tree, by = c("parent_compound.class_up7" = "compound_class")) %>%
  rename(parent_compound.class_up8 = parent_compound.class) %>%
  left_join(a05_taxonomic_tree, by = c("parent_compound.class_up8" = "compound_class")) %>%
  rename(parent_compound.class_up9 = parent_compound.class)

rm(a04d_ALL.Infos_API.ClassyFire)

# CCs assigned by ClassyFire
a08a_anthropogens_compound.classes_whole.taxonomic.tree <- a07_anthropogens_compound.classes_whole.taxonomic.tree %>%
  select(Data : compound_class)

# Parent classes (one row per compound and parent class)
a08b_anthropogens_compound.classes_whole.taxonomic.tree <- a07_anthropogens_compound.classes_whole.taxonomic.tree %>%
  select(-compound_class_category, -compound_class) %>%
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

rm(a07_anthropogens_compound.classes_whole.taxonomic.tree)


a09_anthropogens_compound.classes_whole.taxonomic.tree <- bind_rows(
  a08a_anthropogens_compound.classes_whole.taxonomic.tree,
  a08b_anthropogens_compound.classes_whole.taxonomic.tree
  ) %>%
  arrange(ID, compound_class_category, compound_class) %>%
  filter(compound_class != "NA") %>%

  # Parent classes already assigned by ClassyFire are not added twice
  group_by(ID, compound_class) %>%
  mutate(n = n()) %>%
  ungroup() %>%
  filter(!(compound_class_category == "parent.compound.class (added according to ClassyFire taxonomic tree)" & n > 1)) %>%
  select(-n) %>%

  # Monoisotopic mass and MS-ready SMILES
  left_join(a01_List_anthropogens_masses, by = "Msready_inchikey")

rm(a08a_anthropogens_compound.classes_whole.taxonomic.tree, a08b_anthropogens_compound.classes_whole.taxonomic.tree)

saveRDS(
  a09_anthropogens_compound.classes_whole.taxonomic.tree,
  file.path(out_dir, "a09_anthropogens_compound.classes_whole.taxonomic.tree.rds")
)
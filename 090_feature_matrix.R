#######################################################################################################
# 090 Feature matrix
#
# Builds the binary compound class (CC) feature matrix (one row per compound, one column per CC).
#
# PART 1 (before Python): full feature matrix for model development
#   Input:  output/070_data_compilation/c08_All.Together.rds   all compounds in long format (one row per compound and CC)
#   Output: output/090_feature_matrix/model.data_all.Data_pre.rds   training and non-training compounds, all CCs
#
#   Number of CCs:
#   - 2,842 CCs occur in the training compounds; 2,839 remain after removing the three CCs present in
#     >= 98% of training compounds (step 4). These 2,839 CCs enter predictor selection (RFECV).
#   - The matrix contains more columns, as columns are built from training AND non-training compounds
#     (2,855 columns). CCs without any occurrence in the training compounds (non-training CCs plus the
#     three removed CCs) have value 0 for all training compounds and therefore no effect on the model.
#   - The published model was developed on 2,862 columns, as two further non-training datasets were
#     included at that time; 7 CCs occurred only there. The Python notebook therefore uses the published
#     column list (precomputed/P00_published_feature_columns.csv) and sets these 7 CCs to 0. None of
#     them is among the 1,747 CCs selected by RFECV.
#
# PART 2 (after Python chapter 140): feature matrix reduced to the CCs selected by RFECV
#   Input:  output/140_predictor_selection_rfecv/P04_rfecv_selected_features_1747.csv
#   Output: output/090_feature_matrix/model.data_all.Data_pre_ONLY.Selected.Features.by.RFECV.rds
#
# Run from the repository root (working directory = repository root).
#######################################################################################################

library(tidyverse)
library(Matrix)
library(data.table)

c08_All.Together <- readRDS("output/070_data_compilation/c08_All.Together.rds")


#######################################################################################################
# (1) Remove duplicate compound-CC combinations
#######################################################################################################
# Some CCs are listed twice per compound (e.g. as ClassyFire superclass and as ClassyFire class)
d01_All.Together_pre <- c08_All.Together %>%
  select(
    - compound_class_category,
    - Monoiso_Mass
  ) %>%
  distinct(Data, ID, compound_class, .keep_all = TRUE)


#######################################################################################################
# (2) Flag compounds contained in both training datasets (anthropogenic AND natural)
#######################################################################################################
# Matching via MS-ready InChIKey: compounds listed in both datasets are assigned to the class "both"
X <- d01_All.Together_pre %>%
  group_by(ID, Data) %>%
  reframe(
    Msready_inchikey = unique(Msready_inchikey)
  ) %>%
  ungroup() %>%
  
  mutate(
    Data_ = if_else(
      Data == "(d) Compounds of anthropogenic origin (NORMAN SusDat)" |
        Data == "(e) Naturally occurring compounds",
      "Trainingsdata",
      "No Trainingsdata"
    )
  ) %>%
  
  group_by(Data_, Msready_inchikey) %>%
  mutate(
    n = sum(
      Data == "(d) Compounds of anthropogenic origin (NORMAN SusDat)" |
        Data == "(e) Naturally occurring compounds"
    ),
    Data_ = case_when(
      Data_ == "No Trainingsdata" ~ "No Trainingsdata",
      Data_ == "Trainingsdata" & n == 1 ~ "Trainingsdata (anthropogen OR natural)",
      Data_ == "Trainingsdata" & n == 2 ~ "Trainingsdata (anthropogen AND natural)"
    )
  ) %>%
  ungroup() %>%
  
  select(- n)


# Check: each InChIKey occurs at most once per training dataset
# (otherwise n == 2 could wrongly flag a compound as "both")
stopifnot(
  X %>%
    filter(Data_ != "No Trainingsdata") %>%
    count(Data, Msready_inchikey) %>%
    pull(n) %>%
    max() == 1
)


d01_All.Together_pre2 <- d01_All.Together_pre %>% 
  left_join(
    X,
    by = c("ID", "Msready_inchikey", "Data")
  )  


d01_All.Together <- d01_All.Together_pre2 %>%   
  select(
    ID,
    compound_class,
    Data,
    Data_
  )


#######################################################################################################
# (3) Assign origin class (target variable)
#######################################################################################################
# Compounds outside the training data (e.g. environmental samples, reference standards): "unknown"
r10_all.data_pre1 <- d01_All.Together %>%
  mutate(
    origin = case_when(
      Data == "(d) Compounds of anthropogenic origin (NORMAN SusDat)" & Data_ == "Trainingsdata (anthropogen OR natural)" ~ "anthropogenic",
      Data == "(e) Naturally occurring compounds" & Data_ == "Trainingsdata (anthropogen OR natural)" ~ "natural",
      Data_ == "Trainingsdata (anthropogen AND natural)" ~ "both"
    ),
    origin = if_else(
      is.na(origin),
      "unknown",
      origin
    ),
    origin = as.factor(origin)
  ) %>%
  
  as.data.frame() %>%
  
  arrange(
    origin,
    Data,
    ID,
    compound_class
  ) %>%
  
  select(- Data_)


#######################################################################################################
# (4) Remove uninformative CCs (present in >= 98% of all training compounds)
#######################################################################################################
# Removed: Chemical entities (100%), Organic compounds (99.99%), Hydrocarbon derivatives (98.2%)
y <- r10_all.data_pre1 %>%
  filter(origin != "unknown") %>%
  summarize(
    n.IDs_for.Training = n_distinct(ID)
  )

r10_all.data <- r10_all.data_pre1 %>%
  add_column(
    n.IDs_for.Training = y$n.IDs_for.Training
  ) %>%
  
  mutate(
    Trainingsdata = if_else(
      origin != "unknown",
      "yes",
      "no"
    )
  ) %>%
  
  group_by(Trainingsdata, compound_class) %>%
  mutate(
    n_per.compound.class_in.TraininsData = sum(Trainingsdata == "yes"),
    perc_Trainings.IDs_containing.this.compound.class = n_per.compound.class_in.TraininsData * 100 / n.IDs_for.Training
  ) %>%
  ungroup() %>%
  
  # Very common CCs that are not particularly informative for distinguishing between different chemical profiles:
  ## (1) Chemical entities (in 100% of training compounds)
  ## (2) Organic compounds (in 99.99% of training compounds)
  ## (3) Hydrocarbon derivatives (98.2% of training compounds)
  filter(
    perc_Trainings.IDs_containing.this.compound.class < 98
  ) %>%
  
  select(
    - n.IDs_for.Training,
    - Trainingsdata,
    - n_per.compound.class_in.TraininsData,
    - perc_Trainings.IDs_containing.this.compound.class
  )


# Check: the three uninformative CCs no longer occur in the training compounds
# (note: they are only removed from training compounds; in non-training compounds they are kept
#  and therefore remain as columns of the feature matrix, with value 0 for all training compounds)
common_ccs <- c("Chemical entities", "Organic compounds", "Hydrocarbon derivatives")
stopifnot(!any(r10_all.data$compound_class[r10_all.data$origin != "unknown"] %in% common_ccs))

# Check: number of CCs in the training compounds before (2,842) and after (2,839) removal
stopifnot(n_distinct(r10_all.data_pre1$compound_class[r10_all.data_pre1$origin != "unknown"]) == 2842)
stopifnot(n_distinct(r10_all.data$compound_class[r10_all.data$origin != "unknown"]) == 2839)


#######################################################################################################
# (5) Function: reshape long format to wide binary matrix (one row per compound, one column per CC)
#######################################################################################################
# Built via a sparse matrix to keep memory usage low
to_wide_matrix <- function(long_data) {
  
  X <- sparse.model.matrix(~ compound_class - 1, data = long_data %>% select(compound_class))
  
  cols <- colnames(X)
  sparse_dt <- as.data.table(summary(X))
  setnames(sparse_dt, c("i", "j", "x"), c("row", "col", "value"))
  
  # Add compound metadata to each non-zero entry
  sparse_dt[, `:=`(
    Data = long_data$Data[row],
    ID = long_data$ID[row],
    origin = long_data$origin[row],
    compound_class = cols[col]
  )]
  
  sparse_dt <- sparse_dt[, .(yes_no = sum(value)), by = .(Data, ID, origin, compound_class)]
  
  wide <- dcast(
    sparse_dt,
    Data + ID + origin ~ compound_class,
    value.var = "yes_no",
    fill = 0
  )
  
  # Remove the prefix "compound_class" added by sparse.model.matrix()
  prefix_pattern <- "^compound_class"
  new_names <- ifelse(
    grepl(prefix_pattern, names(wide)),
    sub(prefix_pattern, "", names(wide)),
    names(wide)
  )
  setnames(wide, new_names)
  
  # Dataset labels for the training classes
  wide %>%
    mutate(
      origin = as.character(origin),
      Data.NEW = case_when(
        Data == "(d) Compounds of anthropogenic origin (NORMAN SusDat)" & origin == "anthropogenic" ~ "(d) Compounds of anthropogenic origin",
        Data == "(d) Compounds of anthropogenic origin (NORMAN SusDat)" & origin == "both" ~ "(f) Compounds of anthropogenic AND natural origin",
        Data == "(e) Naturally occurring compounds" & origin == "natural" ~ "(e) Naturally occurring compounds",
        Data == "(e) Naturally occurring compounds" & origin == "both" ~ "(f) Compounds of anthropogenic AND natural origin",
        TRUE ~ Data
      )
    ) %>%
    relocate(Data.NEW, .after = Data) %>%
    arrange(Data.NEW)
}


#######################################################################################################
# PART 1 — before Python: full feature matrix
#######################################################################################################
model.data_all.Data_pre <- to_wide_matrix(r10_all.data)

# Check: size of the training data
stopifnot(sum(model.data_all.Data_pre$origin != "unknown") == 102174)

dir.create("output/090_feature_matrix", recursive = TRUE, showWarnings = FALSE)
saveRDS(model.data_all.Data_pre, "output/090_feature_matrix/model.data_all.Data_pre.rds")


#######################################################################################################
# PART 2 — run after Python chapter 140 (requires the list of 1,747 CCs selected by RFECV)
#######################################################################################################
selected_features <- read.csv("output/140_predictor_selection_rfecv/P04_rfecv_selected_features_1747.csv")

r10_all.data_after.feature.selection <- r10_all.data %>%
  filter(compound_class %in% selected_features$feature)

model.data_all.Data_pre_ONLY.Selected.Features.by.RFECV <- to_wide_matrix(r10_all.data_after.feature.selection)

# Check: all 1,747 selected CCs present as columns
stopifnot(all(selected_features$feature %in% names(model.data_all.Data_pre_ONLY.Selected.Features.by.RFECV)))

dir.create("output/090_feature_matrix", recursive = TRUE, showWarnings = FALSE)
saveRDS(
  model.data_all.Data_pre_ONLY.Selected.Features.by.RFECV,
  "output/090_feature_matrix/model.data_all.Data_pre_ONLY.Selected.Features.by.RFECV.rds"
)



#######################################################################################################
# Table SI 6: training compounds with their CCs and the result of the feature selection
#######################################################################################################
# Too large for Excel (> 1,048,576 rows): saved as compressed CSV
x01_training.data <- d01_All.Together_pre2 %>%
  filter(Data_ != "No Trainingsdata") %>%
  mutate(
    Class = case_when(
      Data == "(d) Compounds of anthropogenic origin (NORMAN SusDat)" & Data_ == "Trainingsdata (anthropogen OR natural)" ~ "AC",
      Data == "(e) Naturally occurring compounds" & Data_ == "Trainingsdata (anthropogen OR natural)" ~ "NC",
      Data_ == "Trainingsdata (anthropogen AND natural)" ~ "AC and NC"
    )
  ) %>%
  arrange(Class, ID) %>%
  mutate(
    RFECV = if_else(compound_class %in% selected_features$feature, "selected", "removed"),
    RFECV = if_else(
      compound_class %in% c("Chemical entities", "Organic compounds", "Hydrocarbon derivatives"),
      "removed before RFECV (present in >98%  of all training molecules)",
      RFECV
    )
  ) %>%
  select(
    Class,
    ID,
    'InChIKey (MS ready)' = Msready_inchikey,
    'SMILES code (MS ready)' = MSready_SMILES,
    'Compound class' = compound_class,
    'Evaluation of compound class by RFECV' = RFECV
  ) 

write.csv(x01_training.data, gzfile("output/090_feature_matrix/x01_training.data.csv.gz"), row.names = FALSE)




# ==============================================================================
# 210 Odds ratios and Figure 3
#
# Univariate odds ratios (ORs, AC vs. NC) of the 1747 CCs selected by RFECV,
# comparison with model-based ORs, numbers reported in the Results and
# Discussion (R+D), Figure 3a-d, and Tables SI 8, SI 9 and SI 18.
#
# Inputs
#   output/090_feature_matrix/model.data_all.Data_pre_ONLY.Selected.Features.by.RFECV.rds
#       1747-feature matrix (090_feature_matrix.R, part 2)
#   output/160_final_model/P140_odds_ratio_AC_vs_NC_after_feature_selection.csv
#       model-based ORs, exp(b_AC - b_NC), of the final model (notebook, chapter 160)
#   output/150_model_evaluation_sscv/P160_PR_model_vs_rule_SSCV_test_portion.csv
#   output/150_model_evaluation_sscv/P160_recall_by_strong_CC_group_SSCV_test_portion.csv
#       rule-based classification vs. ChemOrigin (notebook, chapter 150)
#
# Outputs (output/210_odds_ratios_figure_3/)
#   R20_q01_univariate.ORs_filtered_SI.xlsx         Table SI 18
#   R20_Figure_3a_to_d.png                          Figure 3
#   R20_Figure_3c_rule_vs_ChemOrigin_I.xlsx         Table SI 8
#   R20_Figure_3c_rule_vs_ChemOrigin_II.xlsx        Table SI 9
#
# Terminology
#   Univariate OR: calculated for each CC alone from its occurrence among ACs
#   and NCs (named "OR_marginal" in the code). Model OR: derived from the
#   coefficients of the multinomial model.
# ==============================================================================

library(tidyverse)
library(igraph)
library(patchwork)

out_dir <- "output/210_odds_ratios_figure_3"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)


# ==============================================================================
# (1) Training compounds in long format
# ==============================================================================
feature_matrix <- readRDS(
  "output/090_feature_matrix/model.data_all.Data_pre_ONLY.Selected.Features.by.RFECV.rds"
)

# One row per training compound x CC carried by the compound
train_long <- feature_matrix %>%
  filter(
    Data.NEW %in% c(
      "(d) Compounds of anthropogenic origin",
      "(e) Naturally occurring compounds",
      "(f) Compounds of anthropogenic AND natural origin"
      )
    ) %>%
  select(-Data) %>%
  pivot_longer(
    -c(ID, Data.NEW, origin),
    names_to  = "compound_class",
    values_to = "present"
  ) %>%
  filter(present == 1) %>%
  select(-present)

stopifnot(n_distinct(train_long$ID) == 102174)
stopifnot(n_distinct(train_long$compound_class) == 1747)

# Number of compounds per origin class and per origin class x CC
# (not all CCs occur in all three origin classes, so fewer than 3 x 1747 rows)
train_counts <- train_long %>%
  group_by(origin) %>%
  mutate(
    n_per.origin = n_distinct(ID)
    ) %>%
  group_by(origin, compound_class) %>%
  summarise(
    n_per.origin_per.compound.class = n_distinct(ID),
    n_per.origin = unique(n_per.origin)
  ) %>% 
  ungroup()

# Model-based ORs (AC vs. NC) of the final model
model_ORs <- read_csv(
  "output/160_final_model/P140_odds_ratio_AC_vs_NC_after_feature_selection.csv",
  show_col_types = FALSE
  ) %>%
  select(
    compound_class = Feature, 
    OR_model = `Odds ratio (derived from model coefficient)`
    )


# ==============================================================================
# (2) Univariate ORs (AC vs. NC) with 95% CI -> Table SI 18
#
# For each CC, a 2x2 contingency table (CC present/absent x AC/NC) is built from
# the training data. Compounds of the hybrid class are not considered. CCs absent
# from one origin class receive a Haldane-Anscombe correction and are flagged as
# diagnostic.
# ==============================================================================

# --- Total numbers of ACs and NCs ---------------------------------------------
origin_totals <- train_counts %>% 
  distinct(origin, n_per.origin)

n_AC_total   <- origin_totals %>% 
  filter(origin == "anthropogenic") %>% 
  pull(n_per.origin)

n_NC_total   <- origin_totals %>% 
  filter(origin == "natural") %>% 
  pull(n_per.origin)

n_ACNC_total <- n_AC_total + n_NC_total

# --- Occurrence filter ---------------------------------------------------------
# Only CCs occurring in >= 0.1% of all ACs and NCs are retained, as ORs of rarer
# CCs rest on few compounds and are unstable.
min_pct <- 0.1

# --- Contingency table per CC and univariate OR --------------------------------
q01_univariate.ORs <- train_counts %>%
  filter(origin %in% c("anthropogenic", "natural")) %>%
  select(compound_class, origin, n_per.origin_per.compound.class) %>%
  
  # one row per CC; values_fill = 0: CC absent from this origin class
  pivot_wider(
    names_from  = origin,
    values_from = n_per.origin_per.compound.class,
    values_fill = 0
  ) %>%
  rename(n_ACs = anthropogenic, n_NCs = natural) %>%
  
  mutate(
    n_total   = n_ACs + n_NCs,
    pct_total = 100 * n_total / n_ACNC_total,
    
    # Haldane-Anscombe correction (+0.5 to all cells), only if a CC is absent
    # from one origin class (Haldane 1956; Anscombe 1956)
    haldane_corr = if_else(
      n_ACs == 0 | n_NCs == 0, 
      0.5, 
      0
      ),
    
    a = n_ACs + haldane_corr,                     # ACs with CC
    b = n_NCs + haldane_corr,                     # NCs with CC
    c = (n_AC_total - n_ACs) + haldane_corr,      # ACs without CC
    d = (n_NC_total - n_NCs) + haldane_corr,      # NCs without CC
    
    # univariate OR and 95% CI (Woolf 1955); log() = natural logarithm
    OR_marginal = (a / b) / (c / d),
    se_log      = sqrt(1/a + 1/b + 1/c + 1/d),
    CI_lower    = exp(log(OR_marginal) - 1.96 * se_log),
    CI_upper    = exp(log(OR_marginal) + 1.96 * se_log),
    
    # diagnostic CCs: occurring exclusively in one origin class
    absent_in = case_when(
      n_NCs == 0 ~ "NC",
      n_ACs == 0 ~ "AC",
      TRUE       ~ ""
    ),
    
    passes_filter = pct_total >= min_pct,
    
    effect = case_when(
      absent_in == "NC" ~ "diagnostic (AC)",
      absent_in == "AC" ~ "diagnostic (NC)",
      OR_marginal > 10  ~ "strong (AC)",
      OR_marginal < 0.1 ~ "strong (NC)",
      TRUE              ~ "weak to moderate"
    )
  ) %>%
  select(-haldane_corr, -a, -b, -c, -d, -se_log) %>%
  arrange(desc(OR_marginal))

q01_univariate.ORs_filtered <- q01_univariate.ORs %>% 
  filter(passes_filter)

cat("CCs after filter:", nrow(q01_univariate.ORs_filtered), "of", nrow(q01_univariate.ORs), "\n")
# (CCs occurring only in the hybrid class have no AC vs. NC OR)

# Effect categories
q01_univariate.ORs_filtered %>% count(effect)

# --- Table SI 18 ---------------------------------------------------------------
q01_univariate.ORs_filtered_SI <- q01_univariate.ORs_filtered %>%
  mutate(
    OR_marginal       = round(OR_marginal, 4),
    CI_lower          = round(CI_lower, 4),
    CI_upper          = round(CI_upper, 4),
    `AC fraction (%)` = round(n_ACs * 100 / (n_ACs + n_NCs), 3)   # share of ACs among compounds carrying the CC
  ) %>%
  unite(col = "CI", CI_lower, CI_upper, sep = " - ") %>%
  arrange(effect, desc(OR_marginal)) %>%
  left_join(model_ORs, by = "compound_class") %>%
  select(
    `Compound class`                              = compound_class,
    `OR (univariate)`                             = OR_marginal,
    `95% CI`                                      = CI,
    `Odds ratio (derived from model coefficient)` = OR_model,
    `Effect`                                      = effect,
    `n (ACs)`                                     = n_ACs,
    `n (NCs)`                                     = n_NCs,
    `AC fraction (%)`,
    `CC absent in`                                = absent_in
  )

openxlsx::write.xlsx(q01_univariate.ORs_filtered_SI, file.path(out_dir, "R20_q01_univariate.ORs_filtered_SI.xlsx"))


# ==============================================================================
# (3) Numbers reported in the R+D text
# ==============================================================================
# --- (3a) Collinear example pair: isocoumarans (parent), isobenzofuranones (child)
pair <- c("Isocoumarans", "Isobenzofuranones")

membership <- train_long %>%
  filter(compound_class %in% pair) %>% 
  distinct(ID, origin, compound_class) %>%
  mutate(present = TRUE) %>%
  pivot_wider(
    names_from = compound_class, 
    values_from = present, 
    values_fill = FALSE
    )

crosstab_pair_by_origin <- membership %>%
  mutate(
    combination = case_when(
      Isocoumarans & Isobenzofuranones  ~ "both CCs",
      Isocoumarans & !Isobenzofuranones ~ "Isocoumarans only",
      !Isocoumarans & Isobenzofuranones ~ "Isobenzofuranones only"
      )
    ) %>%
  count(combination, origin) %>%
  pivot_wider(
    names_from = origin, 
    values_from = n, 
    values_fill = 0
    ) %>%
  mutate(
    total = rowSums(
      across(where(is.numeric))
      )
    )

print(crosstab_pair_by_origin)


# Jaccard similarity of the two CCs: compounds carrying both / compounds carrying at least one
# (membership contains only compounds carrying at least one of the two CCs)
n_both <- sum(membership$Isocoumarans & membership$Isobenzofuranones)
n_at_least_one <- nrow(membership)
jaccard        <- n_both / n_at_least_one
cat("Jaccard similarity:", round(jaccard, 3), "\n")


q01_univariate.ORs_filtered %>%
  filter(compound_class %in% pair) %>%
  select(compound_class, OR_marginal, CI_lower, CI_upper, n_ACs, n_NCs) %>%
  print()

# --- (3b) Strong model ORs pointing in the opposite direction ------------------
# Number of CCs with a strong model OR (> 10 or < 0.1) whose univariate OR
# points in the opposite direction. 
model_ORs %>%
  inner_join(
    q01_univariate.ORs_filtered, 
    by = "compound_class"
    ) %>%
  filter(
    # CCs with a strong model OR
    OR_model > 10 | 
      OR_model < 0.1
    ) %>%   
  mutate(
    # Direction of each OR: above 1 = associated with ACs, otherwise with NCs
    direction_model = if_else(
      OR_model > 1, 
      "AC", 
      "NC"
      ),
    direction_marginal = if_else(
      OR_marginal > 1, 
      "AC", 
      "NC"
      )
  ) %>%
  summarise(
    n_strong_model = n(),
    # Number of these CCs whose model OR and univariate OR point in opposite directions
    n_opposite_direction = sum(direction_model != direction_marginal)
  ) %>%
  print()

# --- (3c) Diagnostic CCs with inconspicuous model ORs ---------------------------
# Diagnostic CCs separate ACs from NCs perfectly in the training data, but may
# have inconspicuous model ORs (0.1-10) because collinear parent or child classes
# carry their information. 
q01_univariate.ORs_filtered_SI %>%
  filter(`CC absent in` != "") %>%
  mutate(
    model_category = case_when(
      `Odds ratio (derived from model coefficient)` > 10  ~ "model OR > 10",
      `Odds ratio (derived from model coefficient)` < 0.1 ~ "model OR < 0.1",
      TRUE                                                ~ "model OR 0.1-10 (inconspicuous)"
      )
    ) %>%
  count(Effect, model_category) %>%
  print()

# --- (3d) Distribution of univariate ORs (Figure 3b) ----------------------------
q01_univariate.ORs_filtered %>%
  summarise(
    n_total = n(),
    n_moderate = sum(absent_in == "" & OR_marginal >= 0.1 & OR_marginal <= 10),
    pct = round(100 * n_moderate / n_total, 1)
  ) %>%
  print()

# --- (3e) Diagnostic AC-specific CCs ----------------------------------------------
diagnostic_AC_ccs <- q01_univariate.ORs_filtered %>%
  filter(effect == "diagnostic (AC)") %>%
  pull(compound_class)

print(diagnostic_AC_ccs)
stopifnot("Organofluorides" %in% diagnostic_AC_ccs)

ids_AC_with <- function(ccs) {
  train_long %>%
    filter(origin == "anthropogenic", compound_class %in% ccs) %>%
    distinct(ID) %>%
    pull(ID)
}

ids_organofluorides <- ids_AC_with("Organofluorides")
ids_other_diag      <- ids_AC_with(setdiff(diagnostic_AC_ccs, "Organofluorides"))

cat(length(ids_organofluorides), "ACs carry organofluorides\n")
cat(length(setdiff(ids_other_diag, ids_organofluorides)), "ACs are covered only by diagnostic CCs other than organofluorides\n")

# Halomethanes and trihalomethanes cover all halogens (F, Cl, Br, I). Share of
# the ACs carrying them that are also organofluorides.
stopifnot(all(c("Halomethanes", "Trihalomethanes") %in% diagnostic_AC_ccs))

# Share of organofluorides among the ACs carrying halomethanes
ids_halo   <- ids_AC_with("Halomethanes")
n_halo     <- length(ids_halo)
n_halo_F   <- sum(ids_halo %in% ids_organofluorides)
cat("Halomethanes: ", n_halo, " ACs, of which organofluorides: ", n_halo_F,
    " (", round(100 * n_halo_F / n_halo, 1), "%)\n", sep = "")

# Same for trihalomethanes
ids_trihalo   <- ids_AC_with("Trihalomethanes")
n_trihalo     <- length(ids_trihalo)
n_trihalo_F   <- sum(ids_trihalo %in% ids_organofluorides)
cat("Trihalomethanes: ", n_trihalo, " ACs, of which organofluorides: ", n_trihalo_F,
    " (", round(100 * n_trihalo_F / n_trihalo, 1), "%)\n", sep = "")

# --- (3f) Strong but non-diagnostic CC: organosulfonic acids -----------------------
q01_univariate.ORs_filtered %>%
  filter(compound_class == "Organosulfonic acids and derivatives") %>%
  mutate(ac_fraction = n_ACs / n_total) %>%
  select(compound_class, OR_marginal, n_ACs, n_NCs, n_total, ac_fraction) %>%
  print()


# ==============================================================================
# (4) Figure 3
#   (a) model vs. univariate ORs for collinear CC groups of an example compound
#   (b) distribution of univariate ORs
#   (c) training compounds covered by diagnostic CCs
#   (d) precision-recall: rule-based classification vs. ChemOrigin
# ==============================================================================
col_AC <- "darkred"
col_NC <- "#0072B2"

or_data <- q01_univariate.ORs_filtered %>%
  mutate(
    log10_OR = log10(OR_marginal)
    )

# ------------------------------------------------------------------------------
# (4a) Figure 3a
#
# Example compound: bromosulfophthalein (NORMAN SusDat NS00079056), a training
# compound carrying several groups of strongly collinear CCs.
#
# Jaccard similarity of two CCs: training compounds carrying both CCs /
# training compounds carrying at least one of them (all training compounds,
# incl. hybrid class). Strong collinearity: Jaccard > 0.7.
# Collinear group: connected component of a graph with CCs as nodes and
# strongly collinear pairs as edges. A CC belongs to a group if it is strongly
# collinear with at least one other member, not necessarily with all.
#
# Shown are complete collinear groups that contain at least one of the 10 CCs
# with the largest |log10 model OR|. Within a group, univariate ORs are similar,
# whereas model ORs diverge, partly up to a change in direction.
# ------------------------------------------------------------------------------
bsp_id <- "Norman.SusDat.ID_NS00079056"
jaccard_threshold <- 0.7

# Check that the example compound (bromosulfophthalein) is present in the training data
stopifnot(any(train_long$ID == bsp_id))

# CCs of the example compound with model and univariate ORs
bsp_ors <- train_long %>%
  filter(ID == bsp_id) %>%
  distinct(compound_class) %>%
  left_join(
    model_ORs, 
    by = "compound_class"
    ) %>%
  left_join(
    q01_univariate.ORs_filtered %>%
      select(compound_class, OR_univ = OR_marginal),
    by = "compound_class"
    )

# Checks for the example compound (bromosulfophthalein):
stopifnot(nrow(bsp_ors) == 30)            # it carries 30 CCs (as stated in the paper)
stopifnot(!anyNA(bsp_ors$OR_univ))        # all of them meet the 0.1% occurrence threshold

# --- Pairwise Jaccard similarities -----------------------------------------------
bsp_ccs <- bsp_ors$compound_class

# For each CC of the example compound: IDs of all training compounds carrying it (named list)
bsp_cc_rows <- train_long %>%
  filter(compound_class %in% bsp_ccs) %>%
  distinct(ID, compound_class)                 # each compound only once per CC

# Named list: one entry per CC, containing the IDs of all training compounds carrying this CC
# (e.g. ids_of[["Halomethanes"]])
ids_of <- split(bsp_cc_rows$ID, bsp_cc_rows$compound_class)

# All pairs of CCs of the example compound (combn: one column per pair, rows = first and second CC)
pairs_matrix <- combn(bsp_ccs, 2)
pairs <- tibble(cc1 = pairs_matrix[1, ], cc2 = pairs_matrix[2, ])

# Jaccard similarity per pair: compounds carrying both CCs / compounds carrying at least one
jaccard_bsp <- pairs %>%
  rowwise() %>%                                                    # calculate row by row (per pair)
  mutate(
    n_both  = length(intersect(ids_of[[cc1]], ids_of[[cc2]])),     # compounds with both CCs
    jaccard = n_both / length(union(ids_of[[cc1]], ids_of[[cc2]])) # divided by compounds with at least one
  ) %>%
  ungroup() %>%
  arrange(desc(jaccard))



# --- Collinear groups as connected components ----------------------------------
strong_pairs <- jaccard_bsp %>% filter(jaccard > jaccard_threshold)

g <- graph_from_data_frame(select(strong_pairs, cc1, cc2), directed = FALSE)
comp <- components(g)


collinear_groups <- tibble(
  compound_class = names(comp$membership),
  group_id = as.integer(comp$membership)
  ) %>%
  left_join(
    bsp_ors, 
    by = "compound_class"
    ) %>%
  
  # TRUE if model OR and univariate OR point in opposite directions
  # (one above 1 = associated with ACs, the other below 1 = associated with NCs)
  mutate(
    direction_differs = (OR_model > 1) != (OR_univ > 1)
    ) %>%
  arrange(group_id, desc(OR_model))

group_jaccard <- strong_pairs %>%
  mutate(group_id = as.integer(comp$membership[cc1])) %>%
  group_by(group_id) %>%
  summarise(
    jaccard_min = min(jaccard), 
    jaccard_max = max(jaccard)
  ) %>% 
  ungroup()

# spread_*: range of log10(OR) within the group
group_summary <- collinear_groups %>%
  group_by(group_id) %>%
  summarise(
    members             = paste(compound_class, collapse = " | "),
    n_members           = n(),
    spread_log10_model  = max(log10(OR_model)) - min(log10(OR_model)),
    spread_log10_univ   = max(log10(OR_univ))  - min(log10(OR_univ)),
    n_direction_differs = sum(direction_differs)
  ) %>%
  ungroup() %>% 
  
  left_join(
    group_jaccard, 
    by = "group_id"
    ) %>%
  arrange(desc(spread_log10_model))

cat(nrow(collinear_groups), "of", nrow(bsp_ors), "CCs in",
    nrow(group_summary), "collinear groups\n")

# --- Select groups and prepare plot data -----------------------------------------
top10_model <- bsp_ors %>%
  slice_max(abs(log10(OR_model)), n = 10) %>%
  pull(compound_class)

sel_groups <- collinear_groups %>%
  filter(compound_class %in% top10_model) %>%
  distinct(group_id) %>%
  pull(group_id)

group_order <- group_summary %>%
  filter(group_id %in% sel_groups) %>%
  pull(group_id)                                  # largest model OR spread first

print(group_summary %>% filter(group_id %in% sel_groups), width = Inf)

# Rows ordered by group, within group by model OR (highest on top)
plot_df <- collinear_groups %>%
  filter(group_id %in% sel_groups) %>%
  mutate(group = factor(group_id, levels = group_order)) %>%
  arrange(group, desc(OR_model)) %>%
  mutate(
    row_order = row_number(),
    label     = fct_reorder(compound_class, -row_order)
  )

plot_long <- plot_df %>%
  pivot_longer(c(OR_model, OR_univ), names_to = "type", values_to = "OR") %>%
  mutate(
    type     = factor(recode(type, OR_model = "Model", OR_univ = "Univariate"),
                      levels = c("Univariate", "Model")),   # model bar above univariate bar
    log10_OR = log10(OR)
  )

# One bracket per group, labelled with the Jaccard range
# (within a free-scaled facet, rows occupy positions 1..n)
x_br <- 2.15

brackets <- plot_df %>%
  count(group, group_id, name = "n_members") %>%
  left_join(group_jaccard, by = "group_id") %>%
  mutate(
    y_top   = n_members,
    y_bot   = 1,
    y_mid   = (n_members + 1) / 2,
    jac_txt = if_else(round(jaccard_min, 2) == round(jaccard_max, 2),
                      sprintf("Jaccard\n%.2f", jaccard_min),
                      sprintf("Jaccard\n%.2f–%.2f", jaccard_min, jaccard_max))
  )

p_a <- ggplot(plot_long, aes(x = log10_OR, y = label, fill = type)) +
  geom_vline(xintercept = 0, colour = "black") +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", colour = "grey30") +
  geom_col(position = position_dodge(width = 0.8), width = 0.75,
           colour = "grey30", linewidth = 0.2) +
  
  # brackets: vertical line plus short ticks at both ends
  geom_segment(data = brackets, aes(x = x_br, xend = x_br, y = y_bot, yend = y_top),
               inherit.aes = FALSE, linewidth = 0.3) +
  geom_segment(data = brackets, aes(x = x_br - 0.07, xend = x_br, y = y_top, yend = y_top),
               inherit.aes = FALSE, linewidth = 0.3) +
  geom_segment(data = brackets, aes(x = x_br - 0.07, xend = x_br, y = y_bot, yend = y_bot),
               inherit.aes = FALSE, linewidth = 0.3) +
  geom_text(data = brackets, aes(x = x_br + 0.08, y = y_mid, label = jac_txt),
            inherit.aes = FALSE, hjust = 0, size = 2.4, lineheight = 0.9) +
  
  # groups separated by spacing only, no strip labels
  facet_grid(group ~ ., scales = "free_y", space = "free_y") +
  scale_x_continuous(breaks = -2:2, labels = c("0.01", "0.1", "1", "10", "100")) +
  coord_cartesian(xlim = c(-2.2, 2.3), clip = "off") +
  scale_fill_manual(
    values = c(Model = "#999933", Univariate = "grey77"),
    breaks = c("Model", "Univariate"),
    labels = c("Model OR", "Univariate OR"),
    name   = NULL
  ) +
  labs(x = "OR (AC vs. NC)", y = NULL, tag = "a") +
  theme_classic(base_size = 10) +
  theme(
    legend.position  = "top",
    legend.key.size  = unit(3, "mm"),
    strip.text       = element_blank(),
    strip.background = element_blank(),
    panel.spacing.y  = unit(3, "mm"),
    plot.margin      = margin(5, 45, 5, 5)        # room for the bracket labels
  )

# ------------------------------------------------------------------------------
# (4b) Figure 3b: distribution of univariate ORs
#      Non-diagnostic CCs as histogram, diagnostic CCs as separate edge bars
# ------------------------------------------------------------------------------
non_diag  <- or_data %>% filter(absent_in == "")
n_only_AC <- sum(or_data$absent_in == "NC")       # occurring only in ACs
n_only_NC <- sum(or_data$absent_in == "AC")       # occurring only in NCs

binwidth <- 0.2

# Bin edges of the histogram (log10 OR): from the smallest to the largest value, rounded down/up
# to a multiple of binwidth, so that all bins have the same width and edges at round values
# (e.g. binwidth 0.2, min -2.37 -> first edge -2.4)
breaks <- seq(
  floor(min(non_diag$log10_OR) / binwidth) * binwidth,
  ceiling(max(non_diag$log10_OR) / binwidth) * binwidth,
  by = binwidth
)

hist_df <- non_diag %>%
  mutate(
    # Histogram bin of each CC: intervals [lower edge, upper edge), i.e. a value on an edge
    # belongs to the bin above it; the largest value is included in the last bin
    bin = cut(log10_OR, breaks = breaks, include.lowest = TRUE, right = FALSE)
  ) %>%
  count(bin, .drop = FALSE) %>%
  mutate(x = breaks[as.integer(bin)] + binwidth / 2)

# Positions of the edge bars, with a gap to the histogram
x_left  <- min(breaks) - 0.8
x_right <- max(breaks) + 0.8

edge_df <- tibble(
  x     = c(x_left, x_right),
  n     = c(n_only_NC, n_only_AC),
  group = c("NC", "AC")
)

p_b <- ggplot() +
  geom_col(data = hist_df, aes(x = x, y = n),
           width = binwidth, fill = "grey70", colour = "white", linewidth = 0.2) +
  geom_col(data = edge_df, aes(x = x, y = n, fill = group), width = 0.6) +
  geom_text(data = edge_df, aes(x = x, y = n, label = n), vjust = -0.4, size = 3) +
  geom_vline(xintercept = 0, colour = "black") +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", colour = "black") +
  scale_fill_manual(values = c(AC = col_AC, NC = col_NC), guide = "none") +
  scale_x_continuous(
    breaks = c(x_left, -1, 0, 1, x_right),
    labels = c("absent\nfrom ACs", "0.1", "1", "10", "absent\nfrom NCs")
  ) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = "Univariate OR (AC vs. NC)", y = "Number of CCs", tag = "b") +
  theme_classic(base_size = 10)

# ------------------------------------------------------------------------------
# (4c) Figure 3c: training compounds carrying at least one diagnostic CC of
#      their own origin class
# ------------------------------------------------------------------------------
diag_AC_ccs <- or_data %>% filter(absent_in == "NC") %>% pull(compound_class)   # only in ACs
diag_NC_ccs <- or_data %>% filter(absent_in == "AC") %>% pull(compound_class)   # only in NCs

totals <- train_long %>%
  filter(origin %in% c("anthropogenic", "natural")) %>%
  distinct(ID, origin) %>%
  count(origin, name = "n_total")

covered <- train_long %>%
  filter(
    (origin == "anthropogenic" & compound_class %in% diag_AC_ccs) |
      (origin == "natural"     & compound_class %in% diag_NC_ccs)
  ) %>%
  distinct(ID, origin) %>%
  count(origin, name = "n_with")

coverage_df <- totals %>%
  left_join(covered, by = "origin") %>%
  mutate(
    n_with    = replace_na(n_with, 0),
    n_without = n_total - n_with
  ) %>%
  pivot_longer(c(n_with, n_without), names_to = "status", values_to = "n") %>%
  mutate(
    pct      = 100 * n / n_total,
    origin   = recode(origin, anthropogenic = "ACs", natural = "NCs"),
    fill_key = if_else(status == "n_with", origin, "none"),
    origin   = factor(origin, levels = c("NCs", "ACs"))
  )

print(coverage_df)

p_c <- ggplot(coverage_df, aes(x = origin, y = pct, fill = fill_key)) +
  geom_col(width = 0.6) +
  geom_text(
    aes(label  = sprintf("%.1f%%", pct),
        colour = if_else(fill_key == "none", "black", "white"),
        group  = fill_key),
    position = position_stack(vjust = 0.5), size = 3
  ) +
  scale_colour_identity() +
  scale_fill_manual(
    values = c(NCs = col_NC, ACs = col_AC, none = "grey85"),
    breaks = c("NCs", "ACs", "none"),
    labels = c("NC-diagnostic CC", "AC-diagnostic CC", "No diagnostic CC"),
    name   = NULL
  ) +
  scale_y_continuous(expand = c(0, 0)) +
  labs(x = NULL, y = "Training compounds (%)", tag = "c") +
  theme_classic(base_size = 10) +
  theme(
    legend.position      = "top",
    legend.direction     = "vertical",
    legend.justification = "left",
    legend.text          = element_text(size = 8),
    legend.key.size      = unit(3, "mm"),
    legend.margin        = margin(0, 0, 0, 0)
  )

# ------------------------------------------------------------------------------
# (4d) Figure 3d: precision-recall of the rule vs. ChemOrigin
#      Mean values across the 30 SSCV iterations (test portion)
# ------------------------------------------------------------------------------
pr_mean  <- read_csv("output/150_model_evaluation_sscv/P160_PR_model_vs_rule_SSCV_test_portion.csv",
                     show_col_types = FALSE)
pr_model <- pr_mean %>% filter(method == "model")
pr_rule  <- pr_mean %>%
  filter(method == "rule") %>%
  mutate(lab_nudge_y = if_else(threshold == 50, -0.015, 0))   # shift only "OR > 50" down

pr_labels <- pr_model %>% filter(round(threshold, 2) %in% c(0.1, 0.3, 0.5, 0.7, 0.9))

p_d <- ggplot() +
  geom_line(data = pr_model, aes(x = recall, y = precision), colour = col_AC, linewidth = 0.8) +
  geom_point(data = pr_labels, aes(x = recall, y = precision), colour = col_AC, size = 1.8) +
  geom_point(data = filter(pr_labels, round(threshold, 2) == 0.5),
             aes(x = recall, y = precision), colour = col_AC, size = 4) +
  geom_text(data = pr_labels,
            aes(x = recall, y = precision, label = paste0("p ≥ ", round(threshold, 1))),
            colour = col_AC, size = 3.2, hjust = -0.2, vjust = -0.4) +
  geom_point(data = pr_rule, aes(x = recall, y = precision),
             shape = 21, fill = "grey70", size = 2.5) +
  geom_text(data = pr_rule,
            aes(x = recall, y = precision + lab_nudge_y, label = paste0("OR > ", threshold)),
            hjust = -0.2, size = 3.2) +
  scale_x_continuous(breaks = seq(0.3, 1, 0.1), labels = scales::percent,
                     expand = expansion(mult = c(0, 0.03))) +
  scale_y_continuous(breaks = seq(0.3, 1, 0.1), labels = scales::percent,
                     expand = expansion(mult = c(0, 0.03))) +
  coord_cartesian(xlim = c(0.3, 1), ylim = c(0.3, 1), clip = "off") +
  labs(x = "Recall (ACs)", y = "Precision (ACs)", tag = "d") +
  theme_classic(base_size = 12) +
  theme(plot.tag.location = "margin")

# ------------------------------------------------------------------------------
# (4e) Assembly: row 1 = (a) + (b), row 2 = (c) + (d)
# ------------------------------------------------------------------------------
theme_fig3 <- theme(
  axis.title = element_text(size = 10),
  axis.text  = element_text(size = 9),
  plot.tag   = element_text(size = 12, face = "bold")
)

row_top <- wrap_elements(
  full = (p_a + theme_fig3 + theme(axis.text.y = element_text(size = 8.5))) +
    (p_b + theme_fig3) +
    plot_layout(widths = c(1, 1.4))
)

row_bottom <- wrap_elements(
  full = (p_c + theme_fig3) +
    (p_d + theme_fig3) +
    plot_layout(widths = c(0.6, 1.6))
)

fig3 <- row_top / row_bottom + plot_layout(heights = c(1, 1))

# Final ES&T double-column width
ggsave(file.path(out_dir, "R20_Figure_3a_to_d.png"), fig3,
       width = 17.8, height = 20, units = "cm", dpi = 600)


# ==============================================================================
# (5) Tables SI 8 and SI 9: rule-based classification vs. ChemOrigin
#   SI 8: rule recall/precision per OR threshold and ChemOrigin precision at
#         equal recall (basis for "7 to 32 percentage points")
#   SI 9: ChemOrigin performance (p >= 0.5) for compounds with/without a CC with OR > 10
# All values averaged across the 30 SSCV iterations (test portion).
# ==============================================================================
grp_mean <- read_csv(
  "output/150_model_evaluation_sscv/P160_recall_by_strong_CC_group_SSCV_test_portion.csv",
  show_col_types = FALSE
)

# --- Table SI 8 -----------------------------------------------------------------
# ChemOrigin precision at the recall of each rule point: approx() connects
# neighbouring model points by straight lines (linear interpolation)
model_points <- pr_model %>% arrange(recall)

# Precision of the model curve at the recall of each rule point (linear interpolation between
# neighbouring model points; ties = max: if several model points share a recall value, take the highest precision)
interpolated <- approx(
  x    = model_points$recall,
  y    = model_points$precision,
  xout = pr_rule$recall,
  ties = max
)

rule_points <- pr_rule %>%
  mutate(
    # $y = interpolated precision values
    model_precision = interpolated$y
    )   

table_rule_vs_model <- rule_points %>%
  transmute(
    `OR threshold` = paste0("> ", threshold),
    `Rule recall (%)` = round(100 * recall, 1),
    `Rule precision (%)` = round(100 * precision, 1),
    `ChemOrigin precision at equal recall (%)` = round(100 * model_precision, 1),
    `Difference (percentage points)` = round(100 * (model_precision - precision), 0)
  )

print(table_rule_vs_model)
openxlsx::write.xlsx(table_rule_vs_model, file.path(out_dir, "R20_Figure_3c_rule_vs_ChemOrigin_I.xlsx"))

# --- Table SI 9 -----------------------------------------------------------------
# Table SI 9: formatted columns
table_groups <- grp_mean %>%
  mutate(
    `Compounds carrying a CC with OR > 10` = if_else(as.logical(has_strong_cc), "yes", "no"),
    `Share of ACs (%)` = round(100 * share_of_ACs, 1),
    `ChemOrigin recall (%)` = round(100 * model_recall, 1),
    `ChemOrigin precision (%)` = round(100 * model_precision, 1),
    `Random precision (%) (= share of ACs in group)` = round(100 * ac_prevalence, 1)
  ) %>%
  select(
    `Compounds carrying a CC with OR > 10`,
    `Share of ACs (%)`,
    `ChemOrigin recall (%)`,
    `ChemOrigin precision (%)`,
    `Random precision (%) (= share of ACs in group)`
  )

print(table_groups)
openxlsx::write.xlsx(table_groups, file.path(out_dir, "R20_Figure_3c_rule_vs_ChemOrigin_II.xlsx"))
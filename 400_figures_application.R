# ==============================================================================
# 400 Figures: application to the Trottheide samples
#
# Predicted origin of the non-target peaks of the Trottheide water samples per
# peak cluster (hierarchical clustering, step 050):
#   (1) predicted class per peak (final model, step 300)
#   (2) prevalence of ACs and NCs per sample and cluster
#       = summed intensity of the peaks of a class * 100 / summed intensity of all peaks
#   (3) Figure SI 8a (median prevalence per cluster), Figure SI 8b (distribution)
#
# Inputs
#   output/050_trottheide/x17_SIRIUS.summaries_filter_elements_MZmine_whole.taxonomic.tree.rds
#   output/300_predictions/P150_probabilities_allData_after_feature_selection.csv
#   output/140_predictor_selection_rfecv/P04_rfecv_selected_features_1747.csv
#
# Outputs (output/400_figures_application/)
#   p109x_Balken.Plot_V3.jpg   Figure SI 8a
#   p109_Violine.Plot.jpg      Figure SI 8b
#
# Run from the repository root (working directory = repository root).
# ==============================================================================

library(tidyverse)

out_dir <- "output/400_figures_application"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)


# ==============================================================================
# (1) Predicted class per peak
# ==============================================================================
# Class probabilities of the Trottheide peaks (one row per peak)
a_P150_Trottheide <- read.csv("output/300_predictions/P150_probabilities_allData_after_feature_selection.csv") %>%
  filter(str_detect(Data, "\\(b\\d*\\)")) %>%
  group_by(ID) %>%
  summarise(
    prob_natural       = max(round(prob_natural, 4)),
    prob_anthropogenic = max(round(prob_anthropogenic, 4)),
    prob_both          = max(round(prob_both, 4))
  ) %>%
  ungroup() %>%
  
  # Class with the highest probability if > 0.5, otherwise "unclear"
  mutate(
    max_probability = pmax(prob_natural, prob_anthropogenic, prob_both),
    predicted.class = case_when(
      max_probability == prob_natural       & prob_natural > 0.5       ~ "natural",
      max_probability == prob_anthropogenic & prob_anthropogenic > 0.5 ~ "anthropogenic",
      max_probability == prob_both          & prob_both > 0.5          ~ "both",
      TRUE ~ "unclear"
    )
  ) %>%
  select(-max_probability)

# CCs used by the model
selected_features <- read.csv("output/140_predictor_selection_rfecv/P04_rfecv_selected_features_1747.csv")$feature

# Peaks with intensities per sample; only peaks with at least one of the selected CCs
# have a prediction (the model uses only these CCs)
p100_Trottheide <- readRDS("output/050_trottheide/x17_SIRIUS.summaries_filter_elements_MZmine_whole.taxonomic.tree.rds") %>%
  filter(compound_class %in% selected_features) %>%
  mutate(
    ID = paste("ID", ID, mode, sep = "_")
    ) %>%   # ID as in the feature matrix, e.g. "ID_1161_ESIpos"
  inner_join(
    a_P150_Trottheide, 
    by = "ID"
    )

# Long format: one row per peak and sample with intensity > 0
p103_Trottheide_pred_LONG <- p100_Trottheide %>%
  pivot_longer(
    GWM_4.2006_ML_Aug.2023 : Tornowfliess_downstream_Aug.2023,
    names_to = "sample.name",
    values_to = "Intensity"
  ) %>%
  select(cluster_von, ID, compound_class, predicted.class, sample.name, Intensity) %>%
  filter(Intensity != 0) %>%
  mutate(
    source = case_when(
      str_detect(sample.name, "GWM") ~ "Trottheide (GWA)",
      str_detect(sample.name, "SWM") ~ "Trottheide (SW)",
      TRUE                           ~ "Trottheide (RF)"
    )
  )


# ==============================================================================
# (2) Prevalence of the predicted classes per sample and cluster
# ==============================================================================
# Peaks used for clustering only; one row per peak and sample (CCs collapsed)
p108b_Trottheide_pred_clusters <- p103_Trottheide_pred_LONG %>%
  rename(cluster.name = cluster_von) %>%
  filter(cluster.name != "IDs nicht zum Clustern genutzt") %>%
  mutate(
    cluster.name = if_else(
      cluster.name == "IDs zum Clustern genutzt aber keinem Cluster zugeordnet",
      "Not assigned to a cluster",
      cluster.name
    )
  ) %>%
  group_by(ID, sample.name) %>%
  summarize(
    source = unique(source),
    predicted.class = unique(predicted.class),
    cluster.name = unique(cluster.name),
    Intensity = unique(Intensity),
  ) %>%
  ungroup() %>% 
  
  # Number of peaks per cluster
  group_by(cluster.name) %>%
  mutate(
    cluster.name_n = paste0(cluster.name, " (n=", n_distinct(ID), ")")
    ) %>%
  ungroup()

# Prevalence (%) = intensity sum of a class * 100 / intensity sum of all classes, per sample and cluster
p108d_Trottheide_pred_clusters_prevalences <- p108b_Trottheide_pred_clusters %>%
  group_by(cluster.name, sample.name, predicted.class) %>%
  mutate(
    sum.Intensity_per.class = sum(Intensity)
    ) %>%
  ungroup() %>%
  
  group_by(cluster.name, sample.name) %>%
  mutate(
    sum.Intensity_all.classes = sum(Intensity)
    ) %>%
  ungroup() %>%
  
  group_by(cluster.name_n, sample.name, predicted.class) %>%
  reframe(
    sum.Intensity_per.class = unique(sum.Intensity_per.class),
    sum.Intensity_all.classes = unique(sum.Intensity_all.classes),
    cluster.name = unique(cluster.name)
  ) %>%
  ungroup() %>%
  
  mutate(
    prevalence_perc = sum.Intensity_per.class * 100 / sum.Intensity_all.classes
    )

# Check: prevalences of all classes add up to 100% per sample and cluster
stopifnot(
  p108d_Trottheide_pred_clusters_prevalences %>%
    group_by(cluster.name_n, sample.name) %>%
    summarise(total = sum(prevalence_perc), .groups = "drop") %>%
    filter(abs(total - 100) > 1e-6) %>%
    nrow() == 0
)

# Cluster labels as in the manuscript (order = order in the figures)
cluster_labels <- tribble(
  ~cluster.name,                  ~cluster.label,
  "Unspecific",                   "#1 Unspecific",
  "LW & Effluent GWA 1",          "#2 LW & GWA1-out",
  "LW & Effluent GWA 1 & RW (1)", "#3 LW & GWA1-out & REF",
  "LW",                           "#4 LW",
  "LW & Effluent GWA 1 & RW (2)", "#5 LW & GWA1-out & REF",
  "LW & RW",                      "#6 LW & REF",
  "Not assigned to a cluster",    "Not assigned to a cluster"
)

cluster_labels_n <- cluster_labels %>%
  left_join(
    p108b_Trottheide_pred_clusters %>% group_by(cluster.name) %>% summarise(n = n_distinct(ID)),
    by = "cluster.name"
  ) %>%
  mutate(cluster.label_n = paste0(cluster.label, " (n=", n, ")"))
print(cluster_labels_n)


# ==============================================================================
# (3) Figures SI 8a and 8b
# ==============================================================================

# --- Figure SI 8a: median prevalence of ACs and NCs per cluster ---
p109x_data <- p108d_Trottheide_pred_clusters_prevalences %>%
  filter(predicted.class %in% c("anthropogenic", "natural")) %>%
  group_by(cluster.name, predicted.class) %>%
  summarise(prevalence_median = median(prevalence_perc, na.rm = TRUE), .groups = "drop") %>%
  left_join(cluster_labels_n, by = "cluster.name") %>%
  mutate(
    cluster.label_n = factor(cluster.label_n, levels = cluster_labels_n$cluster.label_n),
    predicted.class = factor(predicted.class, levels = c("anthropogenic", "natural"), labels = c("ACs", "NCs"))
  )

p109x_Balken.Plot_V3 <- ggplot(p109x_data, aes(y = cluster.label_n, x = prevalence_median, fill = predicted.class)) +
  geom_col(
    position = position_dodge2(width = 0.9, reverse = TRUE),
    width = 0.8,
    color = "black",
    linewidth = 0.5,
    alpha = 0.6
  ) +
  geom_text(
    aes(label = round(prevalence_median, 1)),
    position = position_dodge2(width = 0.9, reverse = TRUE),
    hjust = -0.2,
    size = 6
  ) +
  scale_fill_manual(values = c("ACs" = "darkred", "NCs" = "grey44")) +
  theme(
    plot.title    = element_text(size = 20, face = "bold"),
    plot.subtitle = element_text(size = 11),
    axis.text.x   = element_text(angle = 0, hjust = 0.5, vjust = 1, size = 20),
    axis.title.x  = element_text(size = 28),
    axis.title.y  = element_text(size = 28),
    axis.text.y   = element_text(size = 20),
    strip.text    = element_text(size = 18, face = "bold", hjust = 0),
    plot.margin   = margin(t = 20, r = 20, b = 20, l = 20),
    legend.title  = element_text(size = 20),
    legend.text   = element_text(size = 26)
  ) +
  labs(x = "Median prevalence (%)", y = "", fill = "") +
  scale_y_discrete(limits = rev) +   # first cluster at the top
  scale_x_continuous(
    limits = c(0, 80),
    breaks = seq(0, 80, by = 20),
    expand = expansion(mult = c(0, 0.02))
  )

jpeg(file.path(out_dir, "p109x_Balken.Plot_V3.jpg"),
     width = 2400 * 4 * 300 / 640, height = 2400 * 2 * 300 / 640, res = 300, quality = 60)
print(p109x_Balken.Plot_V3)
dev.off()


# --- Figure SI 8b: prevalence of ACs and NCs in the individual samples per cluster ---
p109_data <- p108d_Trottheide_pred_clusters_prevalences %>%
  filter(predicted.class %in% c("anthropogenic", "natural")) %>%
  left_join(cluster_labels, by = "cluster.name") %>%
  mutate(cluster.label = factor(cluster.label, levels = cluster_labels$cluster.label))

p109_Violine.Plot <- ggplot(p109_data, aes(x = predicted.class, y = prevalence_perc, fill = cluster.label)) +
  geom_violin(trim = FALSE) +
  stat_summary(
    fun = median,
    geom = "point",
    size = 3,
    color = "white",
    position = position_dodge(width = 0.9),
    show.legend = FALSE
  ) +
  theme(
    plot.title   = element_text(size = 20, face = "bold"),
    plot.subtitle = element_text(size = 11),
    axis.text.x  = element_text(angle = 0, size = 20, hjust = 0.5, vjust = 1),
    axis.title.x = element_text(size = 28),
    axis.title.y = element_text(size = 28),
    axis.text.y  = element_text(size = 22),
    strip.text   = element_text(size = 18, face = "bold", hjust = 0),
    plot.margin  = margin(t = 20, l = 20),
    legend.title = element_text(size = 16),
    legend.text  = element_text(size = 12)
  ) +
  scale_fill_manual(
    values = c(
      "#1 Unspecific"          = "#A8DADC",
      "#2 LW & GWA1-out"       = "#457B9D",
      "#3 LW & GWA1-out & REF" = "#1D3557",
      "#4 LW"                  = "#E9C46A",
      "#5 LW & GWA1-out & REF" = "#F4A261",
      "#6 LW & REF"                 = "#E76F51",
      "Not assigned to a cluster"   = "#B0B0B0"
    )
  ) +
  labs(x = "Predicted chemical origin", y = "Prevalence (%)", fill = "Cluster name")

jpeg(file.path(out_dir, "p109_Violine.Plot.jpg"),
     width = 2400 * 3.5 * 300 / 640, height = 2400 * 1.5 * 300 / 640, res = 300, quality = 40)
print(p109_Violine.Plot)
dev.off()
#######################################################################################################
# 200 Figures: model development
#
# Publication figures based on the outputs of the Python notebook (chapters 140 and 150):
# Figure SI 5 (RFECV) and Figure SI 7 (SSCV, training vs. test portion).
#
# Run from the repository root (working directory = repository root, e.g. via ChemOrigin.Rproj).
#######################################################################################################

library(tidyverse)

out_dir <- "output/200_figures_model_development"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)


#######################################################################################################
# (1) Model evaluation: precision and recall of the final model, training vs. test portion, Figure SI 7
#######################################################################################################
# Input: SSCV results of the final model (30 iterations each on the training and the test portion;
#        1,747 CCs, probability threshold >= 0.5), long format, one row per split, class and metric

sscv_long <- read.csv(
  "output/150_model_evaluation_sscv/P132_SSCV_reduced_feature_set_optimized_model_train_vs_test_long.csv"
)

sscv <- sscv_long %>%
  mutate(
    data = case_when(
      portion == "train_portion" ~ "Train",
      portion == "test_portion"  ~ "Test"
    ),
    metric = case_when(
      metric == "precision" ~ "Precision",
      metric == "recall"    ~ "Recall"
    ),
    class = case_when(
      class == "anthropogenic" ~ "ACs",
      class == "natural"       ~ "NCs",
      class == "both"          ~ "Hybrid"
    ),
    class = factor(class, levels = c("ACs", "NCs", "Hybrid")),
    value_perc = value * 100
  )


# --- Summary: mean, standard deviation and relative standard deviation per portion, metric and class ---
sscv_summary <- sscv %>%
  group_by(data, metric, class) %>%
  summarize(
    mean_perc     = mean(value_perc),
    sd_perc       = sd(value_perc),
    rel_sd_perc   = round(sd(value_perc) * 100 / mean(value_perc), 2),
  ) %>%
  ungroup() %>% 
  arrange(data, metric, class)

print(sscv_summary)


# Jittered points are placed randomly; fix the seed for reproducible figures
set.seed(42)


# --- (1a) All three classes (Supporting Information) ---
p_sscv_all <- ggplot(
  sscv, 
  aes(
    x = data, 
    y = value_perc, 
    color = data)
  ) +
  geom_boxplot(
    position = position_dodge(width = 0.6), 
    width = 0.5
    ) +
  geom_jitter(
    position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.6),
    size = 2,
    alpha = 0.4
  ) +
  scale_color_manual(
    values = c(
      "Test" = "red",
      "Train" = "black"
      )
    ) +
  facet_wrap(
    metric ~ class, 
    scales = "free_y"
    ) +
  labs(
    x = "Data split",
    y = "Metric value (%)",
    color = ""
  ) +
  theme(
    axis.text.x  = element_text(size = 22, vjust = 0.5, hjust = 0.5),
    axis.text.y  = element_text(size = 24),
    axis.title.x = element_text(size = 30),
    axis.title.y = element_text(size = 30),
    strip.text   = element_text(size = 26),
    legend.title = element_text(size = 30),
    legend.text  = element_text(size = 32)
  )

jpeg(file.path(out_dir, "R11_Precision_Recall_Training_Testset_NEW.jpg"),
     width = 2400 * 1.8, height = 2000 * 2, res = 320, quality = 40)
print(p_sscv_all)
dev.off()


# --- (1b) ACs and NCs only (study scheme) ---
p_sscv_short <- ggplot(sscv %>% filter(class != "Hybrid"), aes(x = data, y = value_perc, color = data)) +
  geom_boxplot(position = position_dodge(width = 0.6), width = 0.5) +
  geom_jitter(
    position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.6),
    size = 2,
    alpha = 0.4
  ) +
  scale_color_manual(values = c("Test" = "red", "Train" = "black")) +
  scale_y_continuous(n.breaks = 3) +              # NEW: fewer axis labels
  facet_wrap(metric ~ class, scales = "free_y") +
  labs(
    x = "Data Split",                             # NEW: title case
    y = "Metric Value (%)",                       # NEW: title case
    color = ""
  ) +
  theme(
    axis.text.x  = element_text(size = 40, vjust = 0.5, hjust = 0.5),
    axis.text.y  = element_text(size = 40),       # NEW: 32 -> 40
    axis.title.x = element_text(size = 44),
    axis.title.y = element_text(size = 44),
    strip.text   = element_text(size = 46),
    legend.title = element_text(size = 42),
    legend.text  = element_text(size = 40)        # NEW: 36 -> 40
  )

jpeg(file.path(out_dir, "R11_Precision_Recall_Training_Testset_SHORT_NEW.jpg"),
     width = 2400 * 2, height = 2000 * 1.5, res = 320, quality = 90)   # NEW: quality 40 -> 90
print(p_sscv_short)
dev.off()

#######################################################################################################
# (2) Feature selection: precision and recall vs. number of selected CCs (RFECV), Figure SI 5
#######################################################################################################
# Input: published RFECV run (dense matrix, HPC server; see notebook chapter 140),
#        mean precision and recall per class for each elimination step

rfecv <- read.csv("precomputed/P122b_rfecv_precision_recall_per_class_dense.csv") %>%
  select(n_features, matches("^(precision|recall)_(anthropogenic|natural|both)$")) %>%
  pivot_longer(
    -n_features,
    names_to = c("evaluation_measure", "class"),
    names_sep = "_",
    values_to = "value"
  ) %>%
  mutate(
    value_perc = round(value * 100, 2),
    evaluation_measure = str_to_title(evaluation_measure),
    grid_title = case_when(
      class == "anthropogenic" ~ "ACs",
      class == "natural"       ~ "NCs",
      class == "both"          ~ "Hybrid"
    ),
    grid_title = factor(grid_title, levels = c("ACs", "NCs", "Hybrid"))
  )

p_rfecv <- ggplot(rfecv, aes(x = n_features, y = value_perc, color = evaluation_measure)) +
  geom_point(size = 0.5) +
  geom_line(linewidth = 1.0) +
  geom_vline(xintercept = 1747, color = "grey40", linetype = "dashed", linewidth = 0.5) +
  facet_wrap(. ~ grid_title, ncol = 3) +
  theme_minimal() +
  labs(
    x = "Number of selected CC predictors",
    y = "Mean value (%)",
    color = ""
  ) +
  scale_x_continuous(limits = c(-100, 3100)) +
  scale_color_manual(values = c("Precision" = "black", "Recall" = "brown")) +
  theme(
    strip.text       = element_text(size = 22, face = "bold", hjust = 0.01),
    panel.spacing    = unit(1.5, "lines"),
    axis.title       = element_text(size = 24),
    axis.text.x      = element_text(size = 20),
    axis.text.y      = element_text(size = 20),
    panel.border     = element_rect(color = "black", fill = NA, linewidth = 1),
    strip.background = element_rect(fill = "grey90", color = "black"),
    legend.text      = element_text(size = 22)
  )

jpeg(file.path(out_dir, "R05_Graph_RFECV_ncol3.jpg"),
     width = 2400 * 2, height = 2000 * 0.8, res = 320, quality = 40)
print(p_rfecv)
dev.off()
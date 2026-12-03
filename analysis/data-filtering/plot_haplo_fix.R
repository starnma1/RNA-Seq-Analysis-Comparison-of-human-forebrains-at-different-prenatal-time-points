#!/usr/bin/env Rscript
# Run from the project root: Rscript analysis/data-filtering/plot_haplo_fix.R
# Outputs: Results-presentation/Figures/data-filtering/24_haplo_fix_unique_assignment.png

library(here)
library(tidyverse)
source(here("analysis", "data-filtering", "plot_preprocess.R"))

root <- here()
out_dir <- file.path(root, "Results-presentation", "Figures", "data-filtering")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

input <- plot_input
metadata <- load_plot_metadata() %>%
  mutate(sample_x = row_number())

categories <- c(
  "Assigned",
  "Unassigned: multi-mapping",
  "Unassigned: no features",
  "Unassigned: ambiguity"
)
read_unique_summary <- function(path, source) {
  data <- read_tsv(path, show_col_types = FALSE)
  if (!"Status" %in% names(data) || anyDuplicated(data$Status)) {
    stop("Invalid or repeated featureCounts status in ", source)
  }
  if (!all(c("Assigned", "Unassigned_MultiMapping", "Unassigned_NoFeatures",
             "Unassigned_Ambiguity") %in% data$Status)) {
    stop("Missing expected unique-mode statuses in ", source)
  }

  ids <- run_id(names(data)[-1])
  check_samples(ids, metadata, source)
  names(data)[-1] <- ids
  long <- data %>% pivot_longer(-Status, names_to = "run", values_to = "records")
  if (anyNA(long$records) || any(!is.finite(long$records)) ||
      any(long$records < 0)) {
    stop("Invalid featureCounts records in ", source)
  }
  unexpected <- long %>%
    filter(!Status %in% c(
      "Assigned", "Unassigned_MultiMapping", "Unassigned_NoFeatures",
      "Unassigned_Ambiguity"
    ), records > 0)
  if (nrow(unexpected)) {
    stop("Unexpected non-zero featureCounts statuses in ", source, ": ",
         paste(unique(unexpected$Status), collapse = ", "))
  }

  long %>%
    filter(Status %in% c(
      "Assigned", "Unassigned_MultiMapping", "Unassigned_NoFeatures",
      "Unassigned_Ambiguity"
    )) %>%
    mutate(
      category = recode(
        Status,
        Assigned = "Assigned",
        Unassigned_MultiMapping = "Unassigned: multi-mapping",
        Unassigned_NoFeatures = "Unassigned: no features",
        Unassigned_Ambiguity = "Unassigned: ambiguity"
      ),
      category = factor(category, levels = categories)
    )
}

before <- read_unique_summary(
  input("quantification", "Output", "featurecounts-06112026",
        "featurecounts_summary_unique.tsv"),
  "pre-fix unique featureCounts summary"
)
after <- read_unique_summary(
  input("quantification", "Output", "featurecounts_summary_unique.tsv"),
  "post-fix unique featureCounts summary"
)

before_assigned <- before %>%
  filter(Status == "Assigned") %>%
  transmute(run, before_records = records)
after_assigned <- after %>%
  filter(Status == "Assigned") %>%
  transmute(run, after_records = records) %>%
  left_join(before_assigned, by = "run") %>%
  mutate(additional_records = after_records - before_records)
if (nrow(after_assigned) != nrow(metadata) ||
    anyNA(after_assigned$before_records) ||
    any(after_assigned$additional_records <= 0)) {
  stop("Expected every sample to have more unique assigned records after the fix")
}

stack_categories <- c(
  "Assigned before fix",
  "Additional unique reads",
  "Unassigned: multi-mapping",
  "Unassigned: no features",
  "Unassigned: ambiguity"
)
post_unassigned <- after %>%
  filter(Status != "Assigned") %>%
  transmute(run, category = as.character(category), records)
plot_data <- bind_rows(
  before_assigned %>%
    transmute(run, category = "Assigned before fix", records = before_records),
  after_assigned %>%
    transmute(run, category = "Additional unique reads",
              records = additional_records),
  post_unassigned
) %>%
  left_join(before_assigned, by = "run") %>%
  left_join(metadata, by = "run") %>%
  mutate(category = factor(category, levels = stack_categories)) %>%
  group_by(run) %>%
  mutate(
    total = sum(records),
    pct = 100 * records / total
  ) %>%
  ungroup()
if (anyNA(plot_data$sample_x) || any(!is.finite(plot_data$pct)) ||
    any(plot_data$total <= 0)) {
  stop("Invalid or incomplete featureCounts summaries")
}
bar_totals <- plot_data %>%
  group_by(run) %>%
  summarise(pct = sum(pct), .groups = "drop")
if (any(abs(bar_totals$pct - 100) > 1e-8)) {
  stop("Unique-mode featureCounts percentages must sum to 100 per sample")
}
stack_totals <- plot_data %>%
  group_by(run) %>%
  summarise(total = sum(records), .groups = "drop") %>%
  arrange(run)
post_totals <- after %>%
  group_by(run) %>%
  summarise(total = sum(records), .groups = "drop") %>%
  arrange(run)
if (!identical(stack_totals$run, post_totals$run) ||
    any(stack_totals$total != post_totals$total)) {
  stop("Stacked categories do not match post-fix featureCounts totals")
}

additional_labels <- plot_data %>%
  filter(category == "Additional unique reads") %>%
  mutate(
    label_y = 100 * before_records / total + pct / 2,
    label = sprintf("+%.1f%%", pct)
  )
mean_additional_pct <- mean(additional_labels$pct)

base_theme <- theme_minimal(base_size = 12) +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position = "bottom",
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6)
  )

plot <- ggplot(plot_data, aes(x = sample_x, y = pct, fill = category)) +
  geom_col(
    width = 0.78,
    position = position_stack(reverse = TRUE),
    colour = "white",
    linewidth = 0.15
  ) +
  geom_text(
    data = additional_labels,
    aes(x = sample_x, y = label_y, label = label),
    inherit.aes = FALSE,
    colour = "white",
    fontface = "bold",
    size = 2.2
  ) +
  scale_x_continuous(
    breaks = metadata$sample_x,
    labels = metadata$run,
    expand = expansion(mult = c(0.01, 0.01))
  ) +
  scale_y_continuous(breaks = seq(0, 100, 20), expand = c(0, 0)) +
  coord_cartesian(ylim = c(0, 100)) +
  scale_fill_manual(
    values = c(
      "Assigned before fix" = "#80B6E9",
      "Additional unique reads" = "#2D9B76",
      "Unassigned: multi-mapping" = "#F35053",
      "Unassigned: no features" = "#48484E",
      "Unassigned: ambiguity" = "#F5A45D"
    ),
    breaks = stack_categories,
    drop = FALSE
  ) +
  labs(
    title = "Unique reads assigned after the reference fix",
    subtitle = sprintf(
      "Added segment is %.1f%% of post-fix records on average",
      mean_additional_pct
    ),
    x = "Sample (ordered by weeks post-conception)",
    y = "FeatureCounts records (%)",
    fill = NULL
  ) +
  base_theme

ggsave(
  file.path(out_dir, "24_haplo_fix_unique_assignment.png"),
  plot,
  width = 18,
  height = 8,
  dpi = 180,
  bg = "white"
)

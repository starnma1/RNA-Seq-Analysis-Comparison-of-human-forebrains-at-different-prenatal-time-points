#!/usr/bin/env Rscript
# Run from the project root: Rscript analysis/data-filtering/plot_count_transformation.R
# Output: Results-presentation/Figures/data-filtering/25_count_transformation.png

library(edgeR)
library(here)
library(tidyverse)
source(here("analysis", "data-filtering", "plot_preprocess.R"))

out_dir <- here("Results-presentation", "Figures", "data-filtering")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

plot_inputs <- load_plot_data()
meta <- plot_inputs$metadata
counts <- plot_inputs$protein_counts
annotation <- plot_inputs$genes %>% filter(gene_biotype == "protein_coding")
sample_run <- "ERR2598120"

sample_meta <- meta %>% filter(run == sample_run)
if (nrow(sample_meta) != 1L || sample_meta$sex != "female" || sample_meta$wpc != 16) {
  stop("Expected ", sample_run, " to be a female 16 WPC sample")
}
keep <- plot_inputs$age$keep
unadjusted_cpm <- plot_inputs$age$unadjusted_cpm[, sample_run]
tmm_cpm <- plot_inputs$age$cpm[, sample_run]
log_cpm <- plot_inputs$age$log_cpm[, sample_run]

selected_names <- c("TUBA1A", "IGF1R", "HIF1A", "SBNO1", "ZER1", "DCAKD",
                    "HPS4", "PCSK7", "NDUFB9", "COL22A1", "TAGAP", "ENPP6",
                    "CFTR", "ADGRG7", "DRC11L", "SAA1")
selected_annotation <- annotation %>% filter(gene_name %in% selected_names)
if (nrow(selected_annotation) != length(selected_names) ||
    anyDuplicated(selected_annotation$gene_name) ||
    !setequal(selected_annotation$gene_name, selected_names)) {
  stop("Selected gene names must each have exactly one protein-coding annotation")
}
selected_ids <- selected_annotation$gene_id[match(selected_names, selected_annotation$gene_name)]
if (!all(selected_ids %in% rownames(counts))) stop("Selected genes are missing from the count matrix")
sample_counts <- counts[, sample_run]

selected <- tibble(
  gene_id = selected_ids,
  gene_name = selected_names,
  retained = keep[match(selected_ids, rownames(counts))],
  raw = unname(sample_counts[selected_ids]),
  filtered = if_else(retained, raw, NA_real_),
  cpm = unname(unadjusted_cpm[selected_ids]),
  tmm_cpm = unname(tmm_cpm[selected_ids]),
  log_cpm = unname(log_cpm[selected_ids])
) %>%
  mutate(gene_id = factor(gene_id, levels = rev(gene_id)))

stage_names <- c(raw = "Raw\nreads", filtered = "After filter\nreads",
                 cpm = "Library size\nCPM", tmm_cpm = "TMM\nCPM",
                 log_cpm = "Final\nlog2-CPM")
plot_data <- selected %>%
  pivot_longer(all_of(names(stage_names)), names_to = "stage", values_to = "value") %>%
  group_by(stage) %>%
  mutate(intensity = percent_rank(value)) %>%
  ungroup() %>%
  mutate(
    stage = factor(stage, levels = names(stage_names), labels = stage_names),
    label = case_when(
      is.na(value) & stage == stage_names["filtered"] ~ "removed",
      is.na(value) ~ "\u2014",
      stage %in% stage_names[c("raw", "filtered")] ~ scales::comma(value, accuracy = 1),
      TRUE ~ formatC(value, format = "f", digits = 2, big.mark = ",")
    )
  )

gene_labels <- setNames(selected$gene_name, selected$gene_id)
p <- ggplot(plot_data, aes(stage, gene_id)) +
  geom_tile(aes(fill = intensity), colour = "white", linewidth = 0.6) +
  geom_text(aes(label = label, colour = !is.na(intensity) & intensity > 0.65),
            size = 4.2, show.legend = FALSE) +
  scale_x_discrete(position = "top", expand = expansion(add = 0)) +
  scale_y_discrete(labels = gene_labels, expand = expansion(add = 0)) +
  scale_fill_gradient(low = "#E8F2F9", high = "#1A5686", na.value = "#F1F1F1",
                      guide = "none") +
  scale_colour_manual(values = c("FALSE" = "#172B3B", "TRUE" = "white"),
                      guide = "none") +
  labs(
    title = "From raw reads to log2-CPM",
    subtitle = paste0(    "Female, 16 WPC  |  ", sample_run),
    x = NULL, y = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 21),
    plot.subtitle = element_text(size = 13, margin = margin(b = 8)),
    axis.text.x = element_text(face = "bold", size = 12, lineheight = 0.95),
    axis.text.y = element_text(size = 13),
    panel.grid = element_blank(),
    plot.margin = margin(12, 14, 12, 14)
  )

ggsave(file.path(out_dir, "25_count_transformation.png"), p,
       width = 9, height = 12, dpi = 180, bg = "white")
message("Saved count transformation plot to ", out_dir)

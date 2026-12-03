#!/usr/bin/env Rscript
# Run from the project root: Rscript analysis/data-filtering/table_haplo_fix_genes.R

library(here)
library(tidyverse)

root <- here()
table_dir <- file.path(root, "Results-presentation", "Tables", "data-filtering")
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

read_counts <- function(path) {
  if (!file.exists(path)) stop("Missing input: ", path)
  data <- read_csv(path, show_col_types = FALSE)
  fields <- c("gene_id", "gene_name", "gene_biotype", "gene_length")
  if (!all(fields %in% names(data)) ||
      anyNA(data$gene_id) || anyDuplicated(data$gene_id)) {
    stop("Invalid gene annotations in ", path)
  }
  sample_cols <- setdiff(names(data), fields)
  if (!length(sample_cols)) stop("No sample columns in ", path)
  counts <- as.matrix(data[, sample_cols])
  if (!is.numeric(counts) || anyNA(counts) || any(!is.finite(counts)) ||
      any(counts < 0) || any(counts != floor(counts))) {
    stop("Invalid gene counts in ", path)
  }
  list(data = data, sample_cols = sample_cols, totals = rowSums(counts))
}

before <- read_counts(file.path(
  root, "quantification", "Output", "featurecounts-06112026",
  "gene_counts_annotated_unique.csv"
))
after <- read_counts(file.path(
  root, "quantification", "Output", "gene_counts_annotated_unique.csv"
))
if (!setequal(before$sample_cols, after$sample_cols) ||
    !setequal(before$data$gene_id, after$data$gene_id)) {
  stop("Before and after counts must contain the same samples and genes")
}
before_order <- match(after$data$gene_id, before$data$gene_id)
if (!identical(after$data$gene_name, before$data$gene_name[before_order]) ||
    !identical(after$data$gene_biotype, before$data$gene_biotype[before_order])) {
  stop("Before and after gene annotations do not match")
}

changes <- tibble(
  gene_id = after$data$gene_id,
  gene = after$data$gene_name,
  before = before$totals[before_order],
  after = after$totals,
  change = after - before
)
top <- bind_rows(
  changes %>% filter(change > 0) %>% arrange(desc(change), gene_id) %>% slice_head(n = 5),
  changes %>% filter(change < 0) %>% arrange(change, gene_id) %>% slice_head(n = 5)
)
if (nrow(top) != 10) stop("Expected at least five increases and five decreases")

write_tsv(top, file.path(table_dir, "haplo_fix_top_gene_changes.tsv"))
table_grob <- gridExtra::tableGrob(
  top %>%
    transmute(
      Gene = gene,
      Before = scales::comma(before),
      After = scales::comma(after),
      Change = paste0(if_else(change > 0, "+", "-"), scales::comma(abs(change)))
    ),
  rows = NULL,
  theme = gridExtra::ttheme_minimal(
    base_size = 11,
    core = list(fg_params = list(col = if_else(top$change > 0, "#38745B", "#A45656")))
  )
)
width <- grid::convertWidth(sum(table_grob$widths), "in", valueOnly = TRUE) + 0.4
height <- max(grid::convertHeight(sum(table_grob$heights), "in",
                                  valueOnly = TRUE) + 0.4, width + 0.8)
ggsave(
  file.path(table_dir, "haplo_fix_top_gene_changes.png"),
  table_grob,
  width = width,
  height = height,
  dpi = 300,
  bg = "white"
)

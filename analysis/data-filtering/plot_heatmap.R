#!/usr/bin/env Rscript
# Run from the project root: Rscript analysis/data-filtering/plot_heatmap.R
# Output: Results-presentation/Figures/data-filtering/26_heatmap_top50_variable_genes.png

library(here)
library(pheatmap)
source(here("analysis", "data-filtering", "plot_preprocess.R"))

plot_inputs <- load_plot_data()
log_cpm <- plot_inputs$age$log_cpm
metadata <- plot_inputs$metadata
genes <- plot_inputs$genes

gene_sd <- apply(log_cpm, 1, sd)
if (length(gene_sd) < 50 || any(!is.finite(gene_sd)) || sum(gene_sd > 0) < 50) {
  stop("Heatmap requires at least 50 filtered genes with finite, nonzero variance")
}
top_genes <- names(sort(gene_sd, decreasing = TRUE))[seq_len(50)]
heatmap_data <- log_cpm[top_genes, , drop = FALSE]
gene_names <- genes$gene_name[match(top_genes, genes$gene_id)]
gene_names[is.na(gene_names) | gene_names == ""] <-
  top_genes[is.na(gene_names) | gene_names == ""]
sample_annotation <- data.frame(
  Weeks = metadata$wpc,
  Sex = metadata$sex,
  row.names = metadata$run
)

hm <- pheatmap(
  heatmap_data,
  main = "Top 50 variable protein-coding genes",
  scale = "row",
  clustering_distance_rows = "correlation",
  clustering_method = "ward.D",
  treeheight_row = 0,
  cluster_cols = FALSE,
  annotation_col = sample_annotation,
  annotation_colors = list(Sex = plot_sex_colours),
  labels_row = gene_names,
  show_colnames = FALSE,
  silent = TRUE
)

out_dir <- here("Results-presentation", "Figures", "data-filtering")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out_file <- file.path(out_dir, "26_heatmap_top50_variable_genes.png")
png(out_file, width = 10, height = 10, units = "in", res = 300)
grid::grid.newpage()
grid::grid.draw(hm$gtable)
dev.off()

ordered_gene_names <- gene_names[hm$tree_row$order]
print(ordered_gene_names)
message("Saved heatmap to ", out_file)

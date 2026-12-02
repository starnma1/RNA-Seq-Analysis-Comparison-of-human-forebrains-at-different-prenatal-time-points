#!/usr/bin/env Rscript
# Run from the project root: Rscript analysis/data-filtering/plot_sex_analysis.R
# Outputs: Results-presentation/Figures/data-filtering/14_*.png to 20_*.png.

library(here)
library(tidyverse)

root <- here()
out_dir <- file.path(root, "Results-presentation", "Figures", "data-filtering")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

input <- function(...) {
  path <- file.path(root, ...)
  if (!file.exists(path)) stop("Missing input: ", path)
  path
}
run_id <- function(x) sub("_.*$", "", x)
check_samples <- function(ids, metadata, source) {
  if (anyNA(ids) || anyDuplicated(ids) || !setequal(ids, metadata$run)) {
    stop(source, " must contain exactly one entry for every metadata sample")
  }
}
metadata <- read_tsv(input("raw", "samples.tsv"), show_col_types = FALSE) %>%
  select(run, wpc, sex) %>%
  arrange(wpc, run) %>%
  mutate(x = row_number())
if (anyNA(metadata$run) || anyDuplicated(metadata$run) || anyNA(metadata$wpc) ||
    anyNA(metadata$sex) || any(!metadata$sex %in% c("female", "male"))) {
  stop("Sample metadata must have unique run IDs, WPC and female/male sex values")
}
analysis_metadata <- read_tsv(input("analysis", "data", "sample_metadata.tsv"),
                              show_col_types = FALSE)
check_samples(analysis_metadata$run, metadata, "analysis sample metadata")
if (anyNA(analysis_metadata$wpc) ||
    any(analysis_metadata$wpc != metadata$wpc[match(analysis_metadata$run, metadata$run)])) {
  stop("Analysis and raw sample metadata disagree on WPC")
}
fastqc <- read_tsv(input("library_qc", "multiqc", "fastq_qc_report_data",
                         "multiqc_fastqc.txt"), show_col_types = FALSE) %>%
  transmute(run = run_id(Sample), reads = `Total Sequences`)
check_samples(fastqc$run, metadata, "FastQC summary")
if (anyNA(fastqc$reads) || any(!is.finite(fastqc$reads)) || any(fastqc$reads <= 0)) {
  stop("Invalid FastQC sequence totals")
}
genes <- read_csv(input("quantification", "Output", "gene_counts_annotated_unique.csv"),
                  show_col_types = FALSE)
if (!all(c("gene_id", "gene_name", "gene_biotype", "gene_length") %in% names(genes)) ||
    anyNA(genes$gene_id) || anyDuplicated(genes$gene_id)) {
  stop("Invalid annotated gene table")
}
sample_cols <- setdiff(names(genes), c("gene_id", "gene_name", "gene_biotype", "gene_length"))
check_samples(run_id(sample_cols), metadata, "annotated unique gene counts")
counts <- as.matrix(genes[, sample_cols])
if (!is.numeric(counts) || anyNA(counts) || any(!is.finite(counts)) || any(counts < 0)) {
  stop("Invalid annotated gene counts")
}
colnames(counts) <- run_id(sample_cols)
chromosomes <- read_tsv(input("index", "gene_chromosomes.tsv"), show_col_types = FALSE)
if (!all(c("gene_id", "chromosome") %in% names(chromosomes)) ||
    anyNA(chromosomes$gene_id) || anyNA(chromosomes$chromosome) ||
    anyDuplicated(chromosomes$gene_id) ||
    !setequal(chromosomes$gene_id, genes$gene_id)) {
  stop("Chromosome annotation must contain exactly one entry per counted gene")
}
gene_chromosome <- chromosomes$chromosome[match(genes$gene_id, chromosomes$gene_id)]
is_protein <- !is.na(genes$gene_biotype) & genes$gene_biotype == "protein_coding"
is_xy <- is_protein & gene_chromosome %in% c("chrX", "chrY")
is_y <- is_protein & gene_chromosome == "chrY"
if (!all(c("chrX", "chrY") %in% gene_chromosome[is_xy]) || sum(is_y) < 2) {
  stop("Protein-coding genes must include chrX and at least two chrY genes")
}

base_theme <- theme_minimal(base_size = 12) +
  theme(panel.grid.major.x = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "bottom")
save_plot <- function(plot, name, width = 13, height = 6) {
  ggsave(file.path(out_dir, name), plot, width = width, height = height,
         dpi = 180, bg = "white")
}
sex_depth_scales <- function() {
  list(
    scale_colour_manual(name = "Sex", values = c(female = "#D83C85", male = "#2465B1"),
                        labels = c(female = "Female", male = "Male")),
    scale_alpha_continuous(name = "Total reads", range = c(0.4, 1),
                           limits = range(fastqc$reads),
                           labels = scales::label_number(scale = 1e-6, suffix = "M")),
    guides(colour = guide_legend(override.aes = list(alpha = 1)),
           alpha = guide_legend(override.aes = list(colour = "grey25")))
  )
}

all_counts <- counts[, analysis_metadata$run, drop = FALSE]
xy_vst <- DESeq2::vst(all_counts)[is_xy, , drop = FALSE]
if (any(!is.finite(xy_vst))) stop("Invalid transformed X/Y gene counts")
xy_pca <- prcomp(t(xy_vst))
if (sum(xy_pca$sdev^2) == 0) stop("X/Y gene counts have no PCA variance")
xy_variance_pct <- 100 * xy_pca$sdev[1:2]^2 / sum(xy_pca$sdev^2)
xy_scores <- tibble(run = rownames(xy_pca$x), PC1 = xy_pca$x[, 1],
                    PC2 = xy_pca$x[, 2]) %>%
  left_join(metadata, by = "run") %>%
  left_join(fastqc, by = "run")
check_samples(xy_scores$run, metadata, "X/Y PCA scores")
if (anyNA(xy_scores$reads)) stop("Missing FastQC read totals for X/Y PCA samples")

pc_age_plot <- function(scores, variance_pct, component, title, subtitle, filename) {
  save_plot(
    ggplot(scores, aes(x = wpc, y = .data[[component]], colour = sex, alpha = reads)) +
      geom_hline(yintercept = 0, colour = "grey65", linewidth = 0.4) +
      geom_point(size = 3.5) +
      sex_depth_scales() +
      scale_x_continuous(breaks = sort(unique(scores$wpc))) +
      labs(title = title, subtitle = subtitle,
           x = "Weeks post-conception (WPC)",
           y = sprintf("%s (%.1f%% variance)", component,
                       variance_pct[match(component, c("PC1", "PC2"))])) +
      base_theme, filename
  )
}
xy_subtitle <- paste0(sum(is_xy),
                      " protein-coding X/Y genes, variance-stabilized counts; darker = more reads")
pc_age_plot(xy_scores, xy_variance_pct, "PC1", "X/Y chromosome PC1 by developmental age",
            xy_subtitle, "14_xy_pc1_vs_wpc.png")
pc_age_plot(xy_scores, xy_variance_pct, "PC2", "X/Y chromosome PC2 by developmental age",
            xy_subtitle, "15_xy_pc2_vs_wpc.png")
save_plot(
  ggplot(xy_scores, aes(PC1, PC2, colour = sex, alpha = reads)) +
    geom_point(size = 3.5) +
    sex_depth_scales() +
    labs(title = "PCA of protein-coding X/Y chromosome genes",
         subtitle = xy_subtitle,
         x = sprintf("PC1 (%.1f%% variance)", xy_variance_pct[1]),
         y = sprintf("PC2 (%.1f%% variance)", xy_variance_pct[2])) +
    base_theme, "16_xy_pca.png", width = 9)

y_counts <- tibble(run = colnames(counts),
                   reads = colSums(counts[is_y, , drop = FALSE])) %>%
  left_join(metadata, by = "run")
check_samples(y_counts$run, metadata, "Y gene counts")
age_ticks <- metadata %>% group_by(wpc) %>% summarise(x = mean(x), .groups = "drop")
save_plot(
  ggplot(y_counts, aes(x, reads, fill = sex)) +
    geom_col(width = 0.94, colour = "white", linewidth = 0.15) +
    scale_x_continuous(breaks = age_ticks$x, labels = age_ticks$wpc) +
    scale_y_continuous(labels = scales::label_comma()) +
    scale_fill_manual(name = "Sex", values = c(female = "#D83C85", male = "#2465B1"),
                      labels = c(female = "Female", male = "Male")) +
    labs(title = "Protein-coding Y-chromosome gene counts by sample",
         subtitle = paste0("Raw uniquely assigned reads summed across all ", sum(is_y),
                           " protein-coding Y genes; not normalized for read depth"),
         x = "Weeks post-conception (WPC)", y = "Assigned reads") +
    base_theme, "17_y_gene_counts_by_sex.png")

male_runs <- metadata$run[metadata$sex == "male"]
if (length(male_runs) < 3) stop("Y-chromosome PCA requires at least three male samples")
male_counts <- all_counts[, colnames(all_counts) %in% male_runs, drop = FALSE]
male_y_vst <- DESeq2::vst(male_counts)[is_y, , drop = FALSE]
if (any(!is.finite(male_y_vst))) stop("Invalid transformed male Y-gene counts")
male_y_pca <- prcomp(t(male_y_vst))
if (sum(male_y_pca$sdev^2) == 0) stop("Male Y-gene counts have no PCA variance")
male_y_variance_pct <- 100 * male_y_pca$sdev[1:2]^2 / sum(male_y_pca$sdev^2)
male_y_scores <- tibble(run = rownames(male_y_pca$x), PC1 = male_y_pca$x[, 1],
                        PC2 = male_y_pca$x[, 2]) %>%
  left_join(metadata, by = "run") %>%
  left_join(fastqc, by = "run")
check_samples(male_y_scores$run, filter(metadata, sex == "male"), "male Y PCA scores")
if (anyNA(male_y_scores$reads)) stop("Missing FastQC read totals for male Y PCA samples")
male_y_subtitle <- paste0(sum(is_y), " protein-coding Y genes, ", length(male_runs),
                          " male samples; variance-stabilized counts; darker = more reads")
save_plot(
  ggplot(male_y_scores, aes(PC1, PC2, colour = sex, alpha = reads)) +
    geom_point(size = 3.5) +
    sex_depth_scales() +
    labs(title = "PCA of protein-coding Y-chromosome genes in male samples",
         subtitle = male_y_subtitle,
         x = sprintf("PC1 (%.1f%% variance)", male_y_variance_pct[1]),
         y = sprintf("PC2 (%.1f%% variance)", male_y_variance_pct[2])) +
    base_theme, "18_male_y_pca.png", width = 9)
pc_age_plot(male_y_scores, male_y_variance_pct, "PC1",
            "Male Y-chromosome PC1 by developmental age",
            male_y_subtitle, "19_male_y_pc1_vs_wpc.png")
pc_age_plot(male_y_scores, male_y_variance_pct, "PC2",
            "Male Y-chromosome PC2 by developmental age",
            male_y_subtitle, "20_male_y_pc2_vs_wpc.png")
message("Saved seven sex-analysis plots to ", out_dir)

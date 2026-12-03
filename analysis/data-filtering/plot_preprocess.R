#!/usr/bin/env Rscript
# Shared inputs and expression views for the data-filtering plots.
# Raw QC and reference-fix plots retain their original read-level inputs.
# Expression views use current uniquely assigned protein-coding counts:
# filterByExpr with the relevant design, then TMM on filtered library sizes.
# edgeR models use the filtered raw counts and offsets; exploratory plots use
# log2-CPM with prior.count = 2. Run directly to summarize the age-only view.

library(here)
library(tidyverse)

plot_sex_colours <- c(female = "#D83C85", male = "#2465B1")

plot_input <- function(...) {
  path <- here::here(...)
  if (!file.exists(path)) stop("Missing input: ", path)
  path
}

run_id <- function(x) sub("_.*$", "", x)

check_samples <- function(ids, metadata, source) {
  if (anyNA(ids) || anyDuplicated(ids) || !setequal(ids, metadata$run)) {
    stop(source, " must contain exactly one entry for every metadata sample")
  }
}

load_plot_metadata <- function() {
  metadata <- read_tsv(plot_input("raw", "samples.tsv"), show_col_types = FALSE) %>%
    select(run, wpc, sex) %>%
    arrange(wpc, run)
  if (anyNA(metadata$run) || anyDuplicated(metadata$run) ||
      anyNA(metadata$wpc) || any(!is.finite(metadata$wpc)) ||
      anyNA(metadata$sex) || any(!metadata$sex %in% c("female", "male"))) {
    stop("Sample metadata must have unique run IDs, finite WPC and female/male sex")
  }
  metadata
}

age_design <- function(metadata) {
  design <- cbind(Intercept = 1, splines::ns(metadata$wpc, df = 3))
  rownames(design) <- metadata$run
  design
}

expression_views <- function(counts, design) {
  if (!identical(colnames(counts), rownames(design)) ||
      qr(design)$rank != ncol(design)) {
    stop("Expression counts and full-rank design must have the same sample order")
  }
  dge <- edgeR::DGEList(counts)
  keep <- edgeR::filterByExpr(dge, design = design)
  names(keep) <- rownames(counts)
  if (!any(keep)) stop("No protein-coding genes passed edgeR filterByExpr")
  dge <- dge[keep, , keep.lib.sizes = FALSE]
  unadjusted_cpm <- edgeR::cpm(dge, log = FALSE)
  dge <- edgeR::normLibSizes(dge, method = "TMM")
  log_cpm <- edgeR::cpm(dge, log = TRUE, prior.count = 2)
  if (any(!is.finite(log_cpm))) stop("Non-finite TMM log2-CPM values")
  list(keep = keep, dge = dge, unadjusted_cpm = unadjusted_cpm,
       cpm = edgeR::cpm(dge, log = FALSE), log_cpm = log_cpm)
}

pca_view <- function(log_cpm) {
  if (nrow(log_cpm) < 2 || ncol(log_cpm) < 3 || any(!is.finite(log_cpm))) {
    stop("PCA requires at least two genes and three samples with finite values")
  }
  pca <- prcomp(t(log_cpm))
  total_variance <- sum(pca$sdev^2)
  if (!is.finite(total_variance) || total_variance == 0) {
    stop("PCA expression values have no finite variance")
  }
  list(
    scores = tibble(run = rownames(pca$x), PC1 = pca$x[, 1], PC2 = pca$x[, 2]),
    variance_pct = 100 * pca$sdev[1:2]^2 / total_variance
  )
}

load_plot_data <- function() {
  metadata <- load_plot_metadata()
  analysis_metadata <- read_tsv(plot_input("analysis", "data", "sample_metadata.tsv"),
                                show_col_types = FALSE)
  if (!all(c("run", "wpc", "sex") %in% names(analysis_metadata))) {
    stop("Analysis sample metadata must contain run, WPC and sex")
  }
  check_samples(analysis_metadata$run, metadata, "analysis sample metadata")
  matched <- analysis_metadata[match(metadata$run, analysis_metadata$run), ]
  if (anyNA(matched$wpc) || anyNA(matched$sex) ||
      any(matched$wpc != metadata$wpc) || any(matched$sex != metadata$sex)) {
    stop("Analysis and raw sample metadata disagree on WPC or sex")
  }
  annotated <- read_csv(
    plot_input("quantification", "Output", "gene_counts_annotated_unique.csv"),
    show_col_types = FALSE
  )
  annotation_fields <- c("gene_id", "gene_name", "gene_biotype", "gene_length")
  if (!all(annotation_fields %in% names(annotated)) ||
      anyNA(annotated$gene_id) || anyDuplicated(annotated$gene_id)) {
    stop("Invalid annotated gene table")
  }
  sample_cols <- setdiff(names(annotated), annotation_fields)
  check_samples(run_id(sample_cols), metadata, "annotated unique gene counts")
  counts <- as.matrix(annotated[, sample_cols])
  if (!is.numeric(counts) || anyNA(counts) || any(!is.finite(counts)) ||
      any(counts < 0) || any(counts != floor(counts))) {
    stop("Invalid annotated unique gene counts")
  }
  colnames(counts) <- run_id(sample_cols)
  rownames(counts) <- annotated$gene_id
  counts <- counts[, metadata$run, drop = FALSE]
  chromosomes <- read_tsv(plot_input("index", "gene_chromosomes.tsv"),
                          show_col_types = FALSE)
  if (!all(c("gene_id", "chromosome") %in% names(chromosomes)) ||
      anyNA(chromosomes$gene_id) || anyNA(chromosomes$chromosome) ||
      anyDuplicated(chromosomes$gene_id) ||
      !setequal(chromosomes$gene_id, annotated$gene_id)) {
    stop("Chromosome annotation must contain exactly one entry per counted gene")
  }
  genes <- annotated %>%
    select(all_of(annotation_fields)) %>%
    left_join(chromosomes, by = "gene_id")
  is_protein <- !is.na(genes$gene_biotype) & genes$gene_biotype == "protein_coding"
  if (!any(is_protein)) stop("No protein-coding genes found")
  protein_counts <- counts[is_protein, , drop = FALSE]
  design <- age_design(metadata)
  age <- expression_views(protein_counts, design)
  samples <- metadata %>%
    mutate(total_assigned = colSums(counts),
           protein_reads = colSums(protein_counts),
           retained_reads = colSums(age$dge$counts),
           expressed_genes = colSums(age$dge$counts > 0))
  list(metadata = metadata, samples = samples, genes = genes, counts = counts,
       protein_counts = protein_counts, design = design, age = age)
}

if (sys.nframe() == 0L) {
  plot_data <- load_plot_data()
  print(plot_data$samples)
  message(sum(plot_data$age$keep), " protein-coding genes passed the age-design filter")
}

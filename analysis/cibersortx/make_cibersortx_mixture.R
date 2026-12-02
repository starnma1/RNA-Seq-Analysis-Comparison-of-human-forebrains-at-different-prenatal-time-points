#!/usr/bin/env Rscript
# =============================================================================
# make_cibersortx_mixture.R
#
# Builds the CIBERSORTx mixture file (bulk samples to deconvolve).
#
# Input  (analysis/data/)
#   protein_coding_counts.csv   protein-coding genes (Ensembl IDs) x samples,
#                               raw counts, no low-count filter
#   gene_annotation.tsv         gene_id, gene_name, gene_biotype, gene_length
#   sample_metadata.tsv         run, sample_name, wpc, sex, ...
#
# Output (analysis/data/)
#   cibersortx_mixture_TPM.txt  tab-delimited; first column GeneSymbol, then one
#                               column per sample (named by run ID); TPM on a
#                               linear scale (NOT log), as CIBERSORTx requires
#
# Run from the RStudio project (paths are built with here()).
# =============================================================================

library(here)
library(tidyverse)

data_dir <- here("analysis", "data")
out_file <- file.path(data_dir, "cibersortx_mixture_TPM.txt")

counts <- as.matrix(read.csv(file.path(data_dir, "protein_coding_counts.csv"),
                             row.names = 1, check.names = FALSE))
genes  <- read_tsv(file.path(data_dir, "gene_annotation.tsv"), show_col_types = FALSE)
meta   <- read_tsv(file.path(data_dir, "sample_metadata.tsv"), show_col_types = FALSE)
counts <- counts[, meta$run]

# Match gene lengths; drop genes without a usable length
ann <- genes[match(rownames(counts), genes$gene_id), ]
ok  <- !is.na(ann$gene_length) & ann$gene_length > 0
counts <- counts[ok, , drop = FALSE]
ann    <- ann[ok, ]

# Counts -> TPM: reads per kilobase, then scale each sample to 1e6
rpk <- counts / (ann$gene_length / 1000)
tpm <- t(t(rpk) / colSums(rpk)) * 1e6

# Ensembl IDs -> gene symbols (the single-cell reference uses symbols);
# sum TPM of IDs that share a symbol
sym  <- ann$gene_name
keep <- !is.na(sym) & sym != ""
tpm  <- rowsum(tpm[keep, , drop = FALSE], group = sym[keep])

stopifnot(!anyNA(tpm), all(tpm >= 0))

out <- data.frame(GeneSymbol = rownames(tpm), signif(tpm, 5), check.names = FALSE)
write.table(out, out_file, sep = "\t", quote = FALSE, row.names = FALSE)
message("Wrote ", nrow(out), " genes x ", ncol(tpm), " samples to ", out_file)

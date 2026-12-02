#!/usr/bin/env Rscript
# =============================================================================
# DE_spline_composition.R
#
# Collinearity check for a composition-adjusted spline model: can the neural
# cell-type fractions be added as covariates next to age, to ask whether genes
# change with age BEYOND the shift in cell types?
#
# Composition comes from CIBERSORTx (first-trimester brain reference, Braun et
# al. 2023). Only the main neural fractions are used, combined into two
# covariates so the model stays stable with 32 samples:
#   progenitor = Radial glia + Neuronal IPC
#   neuronal   = Neuroblast + Neuron
# Non-neural fractions (fibroblast, vascular, immune, ...) are left out.
#
# RESULT / STATUS: not pursued further. The composition covariates are nearly
# collinear with age (progenitor: Spearman rho with wpc = -0.93, R^2 explained
# by age = 0.91; neuronal: rho = 0.80, R^2 = 0.69), so the model cannot reliably
# separate age from composition. The adjusted model was therefore not fitted;
# this script only documents the check.
#
# Steps
#   1. Load metadata and CIBERSORTx fractions; match samples.
#   2. Build the composition covariates (centred) and check how strongly they
#      overlap with age: Spearman correlation with wpc, and R^2 of each
#      covariate regressed on the age spline (+ sex).
#
# Inputs
#   analysis/data/sample_metadata.tsv
#   analysis/data/Cibersort/cibersort_results_plotting.txt   CIBERSORTx fractions
#
# Output (Results-presentation/analysis-output/)
#   spline_comp_collinearity.tsv   collinearity check
#
# Run from the RStudio project (paths are built with here()).
# =============================================================================

library(splines)
library(here)
library(tidyverse)


# Settings ----
spline_df  <- 3

# Composition covariates: name = sum of these CIBERSORTx columns.
# To use the four neural cell types separately instead, give each its own entry
# (more flexible, but more collinear with age and with each other).
comp_groups <- list(
  progenitor = c("Radial glia", "Neuronal IPC"),
  neuronal   = c("Neuroblast", "Neuron")
)

meta_file  <- here("analysis", "data", "sample_metadata.tsv")
comp_file  <- here("analysis", "data", "Cibersort", "cibersort_results_plotting.txt")
result_dir <- here("Results-presentation", "analysis-output")

###############################################################################

# 1. Load data ----
meta <- read_tsv(meta_file, show_col_types = FALSE)
comp <- read_tsv(comp_file, show_col_types = FALSE)

# CIBERSORTx: one row per sample, run ID in "Mixture"
stopifnot(all(meta$run %in% comp$Mixture))
comp <- comp[match(meta$run, comp$Mixture), ]
stopifnot(all(unlist(comp_groups) %in% names(comp)))


# 2. Composition covariates ----
comp_cov <- sapply(comp_groups, function(cols) rowSums(comp[, cols, drop = FALSE]))
rownames(comp_cov) <- meta$sample_name

# Centre each covariate (mean 0): predictions with covariates = 0 are then at
# the average composition, and the spline intercept stays interpretable.
comp_means <- colMeans(comp_cov)
comp_cov   <- sweep(comp_cov, 2, comp_means)

# Collinearity check: how much of each covariate is explained by age (+ sex)?
# Values close to 1 mean composition and age are nearly the same thing, and the
# model cannot tell them apart well.
age_basis <- ns(meta$wpc, df = spline_df)
colnames(age_basis) <- paste0("age_ns", seq_len(spline_df))
sex_male  <- as.integer(meta$sex == "male")

collin <- tibble(
  covariate        = colnames(comp_cov),
  mean_fraction    = comp_means,
  spearman_vs_wpc  = apply(comp_cov, 2, cor, y = meta$wpc, method = "spearman"),
  r2_explained_by_age = apply(comp_cov, 2, function(v) summary(lm(v ~ age_basis + sex_male))$r.squared)
)
print(collin)
write_tsv(collin, file.path(result_dir, "spline_comp_collinearity.tsv"))

sessionInfo()

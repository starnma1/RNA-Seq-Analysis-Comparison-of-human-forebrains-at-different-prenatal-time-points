#!/usr/bin/env Rscript
# =============================================================================
# DE_spline.R
#
# Differential expression across prenatal brain development, treating age
# (wpc) as a continuous variable. Each gene gets a smooth, non-linear
# trajectory (natural cubic spline), and we test whether that trajectory is
# flat. Age-varying genes are then clustered by the shape of their trajectory.
#
# Steps
#   1. Load the unfiltered protein-coding count matrix + sample metadata; match
#      columns to metadata rows.
#   2. Check every sample is present and put columns in metadata order.
#   3. Design: intercept + ns(wpc, df = 3) (+ sex, when adjust_sex = TRUE).
#      Sex is a covariate: the age test is then "does expression change with
#      age, after allowing males and females to differ in overall level?".
#   4. edgeR: filterByExpr -> TMM -> estimateDisp -> glmQLFit (robust).
#   5. Joint QL F-test on the spline coefficients = "changes with age".
#      A gene counts as age-varying when FDR < fdr_cutoff AND the fitted
#      trajectory explains at least r2_cutoff of its variation across samples
#      (goodness of fit, R^2 >= 0.3 as in Cardoso-Moreira et al. 2019). The
#      F-test asks "is the curve better than flat?"; R^2 asks "does the curve
#      actually describe this gene?", which removes significant but poorly fitted
#      genes (e.g. on/off or bimodal genes).
#   6. Save the fit (for DE_spline_interpretation.R) and the results table.
#
# Inputs
#   analysis/data/protein_coding_counts.csv    protein-coding genes x samples, raw
#                                              counts, no low-count filter (from
#                                              Data-pre-processing.R; filterByExpr
#                                              below is the only filter)
#   analysis/data/sample_metadata.tsv          run, sample_name, wpc, sex, ...
#
# Outputs (Results-presentation/analysis-output/)
#   spline_fit.rds             fitted model + everything the later scripts need
#   spline_DE_all_genes.csv    spline test result for every tested gene
#   spline_DE_sex_genes.csv    sex effect for every tested gene (when adjust_sex)
#   qc_plots.pdf               MDS, BCV and QL dispersion plots
#
# Clustering and figures are done in DE_spline_interpretation.R.
#
# Run from the RStudio project (paths are built with here()).
# =============================================================================

  library(edgeR)
  library(splines)
  library(here)
  library(tidyverse)


# Settings ----
spline_df  <- 3      # flexibility of each gene's trajectory
adjust_sex <- TRUE    # include sex as a covariate (female = reference)
fdr_cutoff <- 0.05
r2_cutoff  <- 0.3    # goodness-of-fit cutoff (Cardoso-Moreira et al. 2019)
n_clusters <- 6      # check the elbow plot in qc_plots.pdf and adjust

count_file <- here("analysis", "data", "protein_coding_counts.csv")   # protein-coding, unfiltered
meta_file  <- here("analysis", "data", "sample_metadata.tsv")
result_dir <- here("Results-presentation", "analysis-output")
figure_dir <- here("Results-presentation", "Figures")

###############################################################################

# 1. Load data ----
dd   <- read_csv(count_file, show_col_types = FALSE)
meta <- read_tsv(meta_file, show_col_types = FALSE)

# Genes as row names; columns are run IDs (ERR...)
counts <- dd %>%
  column_to_rownames(var = names(dd)[1]) %>%
  as.matrix()


# 2. Match samples ----
# Put columns in metadata order, then rename them to sample names
# (DE_spline_interpretation.R joins counts and metadata by sample_name).
stopifnot(setequal(colnames(counts), meta$run))
counts <- counts[, meta$run]
colnames(counts) <- meta$sample_name

# 3. Design matrix ----
age_basis <- ns(meta$wpc, df = spline_df)
colnames(age_basis) <- paste0("age_ns", seq_len(spline_df))

design <- cbind(Intercept = 1, age_basis)

# Sex as a covariate, added AFTER the spline columns so spline_coefs stays 2:4.
# Female is the reference level: sex_male = 1 for males, 0 for females.
# Prediction on an age grid (interpretation and GSEA scripts) sets sex_male = 0,
# so curves are for females; sex shifts curves up/down only, not their shape.
if (adjust_sex) {
  stopifnot(all(meta$sex %in% c("female", "male")))
  design <- cbind(design, sex_male = as.integer(meta$sex == "male"))
}

rownames(design) <- meta$sample_name
spline_coefs <- 1 + seq_len(spline_df)   # columns tested for an age effect



# 4. edgeR: filter, normalise, fit ----
y <- DGEList(counts)
keep <- filterByExpr(y, design = design)
y <- y[keep, , keep.lib.sizes = FALSE]
y <- normLibSizes(y)                     # calcNormFactors() in edgeR < 4.0

y   <- estimateDisp(y, design, robust = TRUE)

fit <- glmQLFit(y, design, robust = TRUE)

# Quality checks
pdf(file.path(result_dir, "qc_plots.pdf"), width = 7, height = 6)

pal <- hcl.colors(100, "Viridis", rev = TRUE)
wpc_idx <- round((meta$wpc - min(meta$wpc)) / diff(range(meta$wpc)) * 99) + 1

mds <- plotMDS(
  y,
  pch = 16,
  cex = 1.4,
  col = pal[wpc_idx],
  main = "MDS (TMM-normalised logCPM)"
)

leg_weeks <- c(4, 8, 12, 16, 20)
leg_idx   <- round((leg_weeks - min(meta$wpc)) / diff(range(meta$wpc)) * 99) + 1
legend("topright", legend = paste(leg_weeks, "wpc"),
       pch = 16, pt.cex = 1.3, col = pal[leg_idx], bty = "n", title = "Age")

plotBCV(y, main = "Biological coefficient of variation")
plotQLDisp(fit, main = "QL dispersion")

dev.off()   # <-- Closes and finalizes qc_plots.pdf


# 5. Test: does expression change with age (any shape)? ----
res <- glmQLFTest(fit, coef = spline_coefs)   # sex (if included) is adjusted for, not tested
print(summary(decideTests(res, p.value = fdr_cutoff)))

# Goodness of fit: how much of each gene's variation across samples the fitted
# spline explains. Observed and fitted values are both log2 CPM with the same
# prior count, using the TMM-adjusted library sizes.
eff_lib    <- y$samples$lib.size * y$samples$norm.factors
obs_logcpm <- cpm(y, log = TRUE, prior.count = 2)
fit_logcpm <- cpm(fitted.values(fit), lib.size = eff_lib, log = TRUE, prior.count = 2)

ss_res <- rowSums((obs_logcpm - fit_logcpm)^2)
ss_tot <- rowSums((obs_logcpm - rowMeans(obs_logcpm))^2)
r2     <- 1 - ss_res / ss_tot

tt <- topTags(res, n = Inf)$table %>%
  rownames_to_column("gene_id") %>%
  mutate(R2 = unname(r2[gene_id])) %>%
  select(gene_id, logCPM, F, PValue, FDR, R2)   # spline logFCs are not interpretable alone

sig_genes <- tt$gene_id[tt$FDR < fdr_cutoff & tt$R2 >= r2_cutoff]

message(sum(tt$FDR < fdr_cutoff), " genes with FDR < ", fdr_cutoff, "; ",
        length(sig_genes), " of them also have R^2 >= ", r2_cutoff,
        " (used as age-varying genes downstream)")

write_csv(tt, file.path(result_dir, "spline_DE_all_genes.csv"))

# Sex effect (male vs female, adjusted for age). Mostly a sanity check:
# expect Y-chromosome genes (e.g. RPS4Y1, DDX3Y, KDM5D) at the top.
if (adjust_sex) {
  res_sex <- glmQLFTest(fit, coef = "sex_male")
  tt_sex  <- topTags(res_sex, n = Inf)$table %>%
    rownames_to_column("gene_id") %>%
    select(gene_id, logFC, logCPM, F, PValue, FDR)   # logFC = log2(male / female)
  message(sum(tt_sex$FDR < fdr_cutoff), " genes differ by sex (FDR < ", fdr_cutoff, ")")
  write_csv(tt_sex, file.path(result_dir, "spline_DE_sex_genes.csv"))
}


# 6. Save fit for the interpretation script ----
saveRDS(
  list(fit          = fit,
       y            = y,             # needed for observed logCPM in the top-genes plot
       age_basis    = age_basis,
       design       = design,
       meta         = meta,
       tt           = tt,
       sig_genes    = sig_genes,
       spline_coefs = spline_coefs,
       fdr_cutoff   = fdr_cutoff,
       r2_cutoff    = r2_cutoff,
       spline_df    = spline_df,
       adjust_sex   = adjust_sex),
  file.path(result_dir, "spline_fit.rds")
)

sessionInfo()

#!/usr/bin/env Rscript
# Run from the project root: Rscript analysis/data-filtering/plot_sex_splines.R
# Fits sex-adjusted age splines and a sex main-effect test with edgeR.
# Outputs:
#   Figures/data-filtering/22_sex_adjusted_spline_top_genes.png
#   Figures/data-filtering/23_sex_effect_volcano.png
#   Tables/data-filtering/22_age_spline_results.tsv
#   Tables/data-filtering/23_sex_effect_results.tsv
#   Tables/data-filtering/23_autosomal_sex_test_summary.tsv

library(edgeR)
library(here)
library(splines)
library(tidyverse)

root <- here()
figure_dir <- file.path(root, "Results-presentation", "Figures", "data-filtering")
table_dir <- file.path(root, "Results-presentation", "Tables", "data-filtering")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

input <- function(...) {
  path <- file.path(root, ...)
  if (!file.exists(path)) stop("Missing input: ", path)
  path
}
save_plot <- function(plot, name, width = 12, height = 7) {
  ggsave(file.path(figure_dir, name), plot, width = width, height = height,
         dpi = 180, bg = "white")
}
check_samples <- function(ids, metadata, source) {
  if (anyNA(ids) || anyDuplicated(ids) || !setequal(ids, metadata$run)) {
    stop(source, " must contain exactly one entry for every metadata sample")
  }
}

metadata <- read_tsv(input("analysis", "data", "sample_metadata.tsv"),
                     show_col_types = FALSE) %>%
  select(run, sex, wpc) %>%
  arrange(wpc, run)
if (nrow(metadata) != 32L || anyNA(metadata$run) || anyDuplicated(metadata$run) ||
    anyNA(metadata$sex) || anyNA(metadata$wpc) ||
    any(!is.finite(metadata$wpc)) ||
    any(!metadata$sex %in% c("female", "male"))) {
  stop("Expected 32 samples with unique run IDs, finite WPC, and female/male sex")
}
metadata <- metadata %>%
  mutate(sex = factor(sex, levels = c("female", "male"),
                      labels = c("Female", "Male")))

counts <- as.matrix(read.csv(input("analysis", "data", "protein_coding_counts.csv"),
                             row.names = 1, check.names = FALSE))
check_samples(colnames(counts), metadata, "Protein-coding count matrix")
if (!is.numeric(counts) || anyNA(counts) || any(!is.finite(counts)) ||
    any(counts < 0) || anyNA(rownames(counts)) || anyDuplicated(rownames(counts))) {
  stop("Invalid protein-coding gene counts")
}
counts <- counts[, metadata$run, drop = FALSE]

gene_annotation <- read_tsv(input("analysis", "data", "gene_annotation.tsv"),
                            show_col_types = FALSE)
if (!all(c("gene_id", "gene_name") %in% names(gene_annotation)) ||
    anyNA(gene_annotation$gene_id) || anyDuplicated(gene_annotation$gene_id) ||
    !setequal(rownames(counts), gene_annotation$gene_id)) {
  stop("Gene annotation must contain one entry for every protein-coding gene")
}
chromosomes <- read_tsv(input("index", "gene_chromosomes.tsv"),
                        show_col_types = FALSE)
if (!all(c("gene_id", "chromosome") %in% names(chromosomes)) ||
    anyNA(chromosomes$gene_id) || anyDuplicated(chromosomes$gene_id) ||
    !all(rownames(counts) %in% chromosomes$gene_id)) {
  stop("Chromosome annotation must contain one entry for every counted gene")
}
chromosome_info <- tibble(
  gene_id = rownames(counts),
  chromosome = chromosomes$chromosome[match(rownames(counts), chromosomes$gene_id)]
) %>%
  mutate(autosomal = chromosome %in% paste0("chr", 1:22))
if (anyNA(chromosome_info$chromosome)) {
  stop("Missing chromosome assignments for protein-coding genes")
}

design <- model.matrix(~ sex + ns(wpc, df = 3), data = metadata)
expected_columns <- c("(Intercept)", "sexMale", paste0("ns(wpc, df = 3)", 1:3))
if (!identical(colnames(design), expected_columns) ||
    qr(design)$rank != ncol(design)) {
  stop("Unexpected or rank-deficient sex-adjusted spline design matrix")
}
rownames(design) <- metadata$run
sex_coefficient <- match("sexMale", colnames(design))
age_coefficients <- match(expected_columns[3:5], colnames(design))

protein_dge <- DGEList(counts = counts)
keep <- filterByExpr(protein_dge, design = design)
if (!any(keep)) stop("No protein-coding genes passed edgeR filterByExpr")
protein_dge <- normLibSizes(protein_dge, method = "TMM")
dge_filt <- protein_dge[keep, metadata$run, keep.lib.sizes = TRUE]
dge_filt <- estimateDisp(dge_filt, design, robust = TRUE)
fit <- glmQLFit(dge_filt, design, robust = TRUE)

age_test <- glmQLFTest(fit, coef = age_coefficients)
sex_test <- glmQLFTest(fit, coef = sex_coefficient)

annotate_results <- function(test) {
  topTags(test, n = Inf)$table %>%
    as.data.frame() %>%
    rownames_to_column("gene_id") %>%
    as_tibble() %>%
    left_join(select(gene_annotation, gene_id, gene_name), by = "gene_id") %>%
    left_join(chromosome_info, by = "gene_id") %>%
    mutate(gene_name = if_else(is.na(gene_name) | gene_name == "",
                               gene_id, gene_name))
}
age_results <- annotate_results(age_test)
sex_results <- annotate_results(sex_test)
fdr_cutoff <- 0.05
autosomal_sex_results <- filter(sex_results, autosomal)
significant_autosomal_sex <- filter(autosomal_sex_results, FDR < fdr_cutoff)

write_tsv(age_results, file.path(table_dir, "22_age_spline_results.tsv"))
write_tsv(sex_results, file.path(table_dir, "23_sex_effect_results.tsv"))

test_summary <- tibble(
  test = c("sex_adjusted_age_spline", "sex_main_effect",
           "autosomal_sex_main_effect"),
  tested_genes = c(nrow(age_results), nrow(sex_results),
                   nrow(autosomal_sex_results)),
  significant_fdr_below_0_05 = c(
    sum(age_results$FDR < fdr_cutoff, na.rm = TRUE),
    sum(sex_results$FDR < fdr_cutoff, na.rm = TRUE),
    nrow(significant_autosomal_sex)
  )
)
write_tsv(test_summary, file.path(table_dir, "23_autosomal_sex_test_summary.tsv"))
print(test_summary)

top_genes <- age_results %>%
  arrange(FDR) %>%
  slice_head(n = 12) %>%
  transmute(
    gene_id,
    gene_label = paste0(gene_name, " (", gene_id, ")\nFDR ",
                        formatC(FDR, format = "e", digits = 2))
  ) %>%
  mutate(gene_label = factor(gene_label, levels = gene_label))
top_gene_ids <- top_genes$gene_id
age_basis <- ns(metadata$wpc, df = 3)
wpc_grid <- seq(min(metadata$wpc), max(metadata$wpc), length.out = 100)
prediction_grid <- expand_grid(wpc = wpc_grid, sex = levels(metadata$sex)) %>%
  mutate(sex = factor(sex, levels = levels(metadata$sex)))
grid_design <- matrix(0, nrow = nrow(prediction_grid), ncol = ncol(design),
                      dimnames = list(NULL, colnames(design)))
grid_design[, "(Intercept)"] <- 1
grid_design[, "sexMale"] <- as.numeric(prediction_grid$sex == "Male")
grid_design[, expected_columns[3:5]] <-
  predict(age_basis, newx = prediction_grid$wpc)

fitted_logcpm <- (
  fit$coefficients[top_gene_ids, , drop = FALSE] %*% t(grid_design) + log(1e6)
) / log(2)
prior_cpm <- 2 / mean(dge_filt$samples$lib.size * dge_filt$samples$norm.factors) * 1e6
fitted_logcpm <- log2(2^fitted_logcpm + prior_cpm)
colnames(fitted_logcpm) <- as.character(seq_len(nrow(prediction_grid)))
fitted_data <- as_tibble(fitted_logcpm, rownames = "gene_id") %>%
  pivot_longer(-gene_id, names_to = "grid_index", values_to = "logCPM") %>%
  mutate(grid_index = as.integer(grid_index)) %>%
  left_join(
    tibble(grid_index = seq_len(nrow(prediction_grid))) %>% bind_cols(prediction_grid),
    by = "grid_index"
  ) %>%
  left_join(top_genes, by = "gene_id")

observed_logcpm <- cpm(dge_filt, log = TRUE, prior.count = 2)
observed_data <- as_tibble(
  observed_logcpm[top_gene_ids, , drop = FALSE],
  rownames = "gene_id"
) %>%
  pivot_longer(-gene_id, names_to = "run", values_to = "logCPM") %>%
  left_join(metadata, by = "run") %>%
  left_join(top_genes, by = "gene_id")

save_plot(
  ggplot(observed_data, aes(wpc, logCPM, colour = sex)) +
    geom_point(size = 1.3, alpha = 0.55) +
    geom_line(data = fitted_data, aes(group = sex), linewidth = 0.9) +
    facet_wrap(vars(gene_label), ncol = 4, scales = "free_y") +
    scale_colour_manual(values = c(Female = "#D83C85", Male = "#2465B1")) +
    scale_x_continuous(breaks = pretty(range(metadata$wpc), n = 5)) +
    labs(
      title = "Top age-associated genes from the sex-adjusted spline model",
      subtitle = paste0(
        "Top 12 by joint age-test FDR; ",
        sum(age_results$FDR < fdr_cutoff, na.rm = TRUE),
        " genes have FDR < ", fdr_cutoff,
        ". Lines are sex-specific fitted log2-CPM; points are observed."
      ),
      x = "Weeks post-conception (WPC)", y = "log2 CPM", colour = "Sex"
    ) +
    theme_minimal(base_size = 11) +
    theme(panel.grid.minor = element_blank(),
          plot.title = element_text(face = "bold")),
  "22_sex_adjusted_spline_top_genes.png", width = 14, height = 10
)

sex_plot_data <- sex_results %>%
  mutate(
    category = case_when(
      !autosomal ~ "Non-autosomal",
      FDR < fdr_cutoff ~ "Autosomal, FDR < 0.05",
      TRUE ~ "Other autosomal"
    ),
    category = factor(category, levels = c(
      "Other autosomal", "Autosomal, FDR < 0.05", "Non-autosomal"
    )),
    neg_log10_p = -log10(pmax(PValue, .Machine$double.xmin))
  )
save_plot(
  ggplot(sex_plot_data, aes(logFC, neg_log10_p, colour = category)) +
    geom_vline(xintercept = 0, colour = "grey65", linewidth = 0.4) +
    geom_point(alpha = 0.7, size = 1.4) +
    scale_colour_manual(values = c(
      "Other autosomal" = "grey75",
      "Autosomal, FDR < 0.05" = "#D55E00",
      "Non-autosomal" = "#6A51A3"
    )) +
    labs(
      title = "Sex effect after adjustment for developmental age",
      subtitle = paste(nrow(significant_autosomal_sex),
                       "autosomal genes have FDR < ", fdr_cutoff),
      x = "Male vs female log2 fold change",
      y = expression(-log[10](P)), colour = NULL
    ) +
    theme_minimal(base_size = 12) +
    theme(panel.grid.minor = element_blank(),
          plot.title = element_text(face = "bold")),
  "23_sex_effect_volcano.png", width = 10, height = 7
)

message("Design columns: ", paste(colnames(design), collapse = ", "))
message("FDR < ", fdr_cutoff, ": ",
        sum(age_results$FDR < fdr_cutoff, na.rm = TRUE),
        " age-associated genes; ", sum(sex_results$FDR < fdr_cutoff, na.rm = TRUE),
        " sex-effect genes; ", nrow(significant_autosomal_sex),
        " autosomal sex-effect genes")
message("Saved plots to ", figure_dir, " and results to ", table_dir)

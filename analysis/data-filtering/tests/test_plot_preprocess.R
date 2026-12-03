#!/usr/bin/env Rscript
# Run from the project root: Rscript analysis/data-filtering/tests/test_plot_preprocess.R

source(here::here("analysis", "data-filtering", "plot_preprocess.R"))

set.seed(42)
counts <- matrix(rpois(600, lambda = 40), nrow = 100,
                 dimnames = list(paste0("gene", 1:100), paste0("sample", 1:6)))
counts[1, ] <- 0
counts[2, ] <- c(1, 0, 0, 0, 0, 0)
counts[3, ] <- c(100, 100, 100, 0, 0, 0)
group <- factor(rep(c("A", "B"), each = 3))
design <- model.matrix(~ group)
rownames(design) <- colnames(counts)

view <- expression_views(counts, design)
reference <- edgeR::DGEList(counts)
keep <- edgeR::filterByExpr(reference, design = design)
reference <- reference[keep, , keep.lib.sizes = FALSE]
unadjusted_cpm <- edgeR::cpm(reference)
reference <- edgeR::normLibSizes(reference, method = "TMM")

stopifnot(
  !view$keep[1], !view$keep[2], view$keep[3],
  identical(unname(view$keep), unname(keep)),
  identical(view$dge$counts, reference$counts),
  isTRUE(all.equal(view$unadjusted_cpm, unadjusted_cpm)),
  isTRUE(all.equal(view$cpm, edgeR::cpm(reference))),
  isTRUE(all.equal(view$log_cpm, edgeR::cpm(reference, log = TRUE, prior.count = 2))),
  all(view$dge$samples$lib.size == colSums(view$dge$counts))
)

intercept_design <- matrix(1, nrow = ncol(counts), ncol = 1,
                           dimnames = list(colnames(counts), "Intercept"))
intercept_view <- expression_views(counts, intercept_design)
stopifnot(!intercept_view$keep[3])

pca <- pca_view(view$log_cpm)
reference_pca <- prcomp(t(view$log_cpm))
stopifnot(
  identical(pca$scores$run, colnames(counts)),
  isTRUE(all.equal(unname(pca$scores$PC1), unname(reference_pca$x[, 1]))),
  isTRUE(all.equal(pca$variance_pct,
                   100 * reference_pca$sdev[1:2]^2 / sum(reference_pca$sdev^2)))
)

bad_design <- design[c(2, 1, 3:6), , drop = FALSE]
error <- tryCatch(expression_views(counts, bad_design), error = identity)
stopifnot(inherits(error, "error"),
          grepl("same sample order", conditionMessage(error), fixed = TRUE))

message("Shared preprocessing tests passed")

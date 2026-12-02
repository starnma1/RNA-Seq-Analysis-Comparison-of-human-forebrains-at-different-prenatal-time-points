#!/usr/bin/env Rscript
# =============================================================================
# DE_spline_composition_interpretation.R
#
# Interpretation of the composition-adjusted spline fit (DE_spline_composition.R).
# Clusters the genes that still change with age after adjusting for neural
# cell-type composition, and runs GO enrichment to see which programs change
# beyond composition (e.g. neuronal maturation) and which are explained by it.
#
# Steps
#   1. Load the adjusted fit.
#   2. Predict trajectories on a fine wpc grid at AVERAGE composition (the
#      centred composition covariates set to 0) and for females (sex_male = 0).
#   3. Elbow plot to choose k; k-means on z-scored trajectories, clusters
#      ordered by peak age.
#   4. Figures: number of genes per category; trajectory clusters.
#   5. GO enrichment (BP): (a) per adjusted cluster; (b) genes explained by
#      composition vs genes age-varying beyond composition.
#
# Inputs
#   Results-presentation/analysis-output/spline_comp_fit.rds
#
# Outputs
#   Results-presentation/analysis-output/spline_comp_clusters.csv
#   Results-presentation/analysis-output/spline_comp_go_clusters.csv
#   Results-presentation/analysis-output/spline_comp_go_categories.csv
#   Results-presentation/Figures/spline_comp_categories.png
#   Results-presentation/Figures/spline_comp_elbow.png
#   Results-presentation/Figures/spline_comp_trajectory_clusters.png
#   Results-presentation/Figures/spline_comp_go_clusters.png
#   Results-presentation/Figures/spline_comp_go_categories.png
#
# Run from the RStudio project (paths are built with here()).
# =============================================================================

library(edgeR)
library(splines)
library(here)
library(tidyverse)
library(clusterProfiler)
library(org.Hs.eg.db)


# Settings ----
n_clusters    <- 6      # set after checking spline_comp_elbow.png
n_grid        <- 100
seed          <- 1
show_category <- 8      # GO terms shown per group in the dot plots

result_dir <- here("Results-presentation", "analysis-output")
figure_dir <- here("Results-presentation", "Figures")
fit_file   <- file.path(result_dir, "spline_comp_fit.rds")

strip <- function(x) sub("\\..*$", "", x)   # drop Ensembl version suffix

###############################################################################

# 1. Load ----
sp <- readRDS(fit_file)

fit          <- sp$fit
age_basis    <- sp$age_basis
design       <- sp$design
meta         <- sp$meta
tt           <- sp$tt
sig_genes    <- sp$sig_genes
comparison   <- sp$comparison
spline_coefs <- sp$spline_coefs

adj_label <- paste0("adjusted for ", paste(names(sp$comp_groups), collapse = " + "),
                    " fractions", if (isTRUE(sp$adjust_sex)) " and sex" else "")


# 2. Trajectories at average composition ----
# All non-age columns (sex, centred composition) are 0: female, average
# composition. They shift curves up/down only, not their shape.
wpc_grid   <- seq(min(meta$wpc), max(meta$wpc), length.out = n_grid)
grid_design <- matrix(0, nrow = n_grid, ncol = ncol(design),
                      dimnames = list(NULL, colnames(design)))
grid_design[, "Intercept"]  <- 1
grid_design[, spline_coefs] <- predict(age_basis, newx = wpc_grid)

grid_logcpm <- (fit$coefficients %*% t(grid_design) + log(1e6)) / log(2)
colnames(grid_logcpm) <- wpc_grid

z <- t(scale(t(grid_logcpm[sig_genes, , drop = FALSE])))


# 3. Clustering ----
set.seed(seed)
k_elbow <- 2:12
wss <- sapply(k_elbow, function(k) kmeans(z, centers = k, nstart = 25, iter.max = 50)$tot.withinss)

p_elbow <- ggplot(tibble(k = k_elbow, wss = wss), aes(k, wss)) +
  geom_line() + geom_point(size = 2) +
  scale_x_continuous(breaks = k_elbow) +
  labs(title = "Elbow plot (composition-adjusted trajectories)",
       x = "Number of clusters (k)", y = "Total within-cluster SS") +
  theme_bw()
ggsave(file.path(figure_dir, "spline_comp_elbow.png"), p_elbow,
       width = 6, height = 4.5, dpi = 300, bg = "white")

set.seed(seed)
km <- kmeans(z, centers = n_clusters, nstart = 50, iter.max = 50)

# Order clusters by peak age (early -> late)
peak_wpc   <- apply(km$centers, 1, function(v) wpc_grid[which.max(v)])
cluster_id <- setNames(match(km$cluster, order(peak_wpc)), names(km$cluster))

cluster_tab <- tibble(gene_id = names(cluster_id), cluster = cluster_id) %>%
  left_join(tt, by = "gene_id") %>%
  arrange(cluster, FDR)
write_csv(cluster_tab, file.path(result_dir, "spline_comp_clusters.csv"))
print(table(cluster = cluster_tab$cluster))


# 4. Figures ----
# 4a. Genes per category (unadjusted vs adjusted)
cat_levels <- c("Age-varying beyond composition", "Explained by composition",
                "Age-varying only after adjustment")
p_cat <- comparison %>%
  filter(category %in% cat_levels) %>%
  count(category) %>%
  mutate(category = factor(category, levels = rev(cat_levels))) %>%
  ggplot(aes(n, category)) +
  geom_col(fill = "#2166AC", width = 0.6) +
  geom_text(aes(label = n), hjust = -0.2, size = 3.5) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(title = "Age-varying genes before and after adjusting for composition",
       subtitle = paste0("Age-varying = FDR < ", sp$fdr_cutoff, " and R² >= ", sp$r2_cutoff,
                         "; ", adj_label),
       x = "Number of genes", y = NULL) +
  theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold"))
print(p_cat)
ggsave(file.path(figure_dir, "spline_comp_categories.png"), p_cat,
       width = 9, height = 3.5, dpi = 300, bg = "white")

# 4b. Trajectory clusters
cluster_labels <- cluster_tab %>%
  count(cluster) %>%
  mutate(label = paste0("Cluster ", cluster, " (n = ", n, ")"))

traj_long <- as_tibble(z, rownames = "gene_id") %>%
  pivot_longer(-gene_id, names_to = "wpc", values_to = "z") %>%
  mutate(wpc = as.numeric(wpc),
         cluster = factor(cluster_id[gene_id], levels = cluster_labels$cluster,
                          labels = cluster_labels$label))

cluster_means <- traj_long %>%
  group_by(cluster, wpc) %>%
  summarise(z = mean(z), .groups = "drop")

p_clusters <- ggplot(traj_long, aes(wpc, z)) +
  geom_line(aes(group = gene_id), colour = "grey60", alpha = 0.05, linewidth = 0.3) +
  geom_line(data = cluster_means, colour = "#B2182B", linewidth = 1.2) +
  geom_rug(data = distinct(meta, wpc), aes(x = wpc), inherit.aes = FALSE,
           sides = "b", colour = "grey30") +
  facet_wrap(~ cluster) +
  labs(title = "Trajectories of genes that change with age beyond composition",
       subtitle = paste0(length(sig_genes), " genes; ", adj_label,
                         "; curves at average composition"),
       x = "Age (wpc)", y = "Scaled expression (z-score)") +
  theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold"))
print(p_clusters)
ggsave(file.path(figure_dir, "spline_comp_trajectory_clusters.png"), p_clusters,
       width = 10, height = 6.5, dpi = 300, bg = "white")


# 5. GO enrichment (BP), universe = all genes tested in the adjusted model ----
universe <- strip(rownames(fit))

run_go <- function(gene_sets, name, height = 9) {
  ora <- compareCluster(gene_sets, fun = "enrichGO",
                        OrgDb = org.Hs.eg.db, keyType = "ENSEMBL",
                        ont = "BP", universe = universe)
  write.csv(as.data.frame(ora), file.path(result_dir, paste0(name, ".csv")), row.names = FALSE)
  p <- dotplot(ora, showCategory = show_category) +
    theme(axis.text.y = element_text(size = 7))
  ggsave(file.path(figure_dir, paste0(name, ".png")), p,
         width = 9, height = height, dpi = 300, bg = "white")
  p
}

# 5a. Per adjusted cluster
go_clusters <- run_go(
  split(strip(cluster_tab$gene_id), paste("Cluster", cluster_tab$cluster)),
  "spline_comp_go_clusters", height = 11
)
print(go_clusters)

# 5b. Explained by composition vs age-varying beyond composition
category_sets <- comparison %>%
  filter(category %in% c("Age-varying beyond composition", "Explained by composition")) %>%
  mutate(gene_id = strip(gene_id)) %>%
  { split(.$gene_id, .$category) }

go_categories <- run_go(category_sets, "spline_comp_go_categories")
print(go_categories)

message("Done. Results in ", result_dir, "; figures in ", figure_dir)
sessionInfo()

#!/usr/bin/env Rscript
# =============================================================================
# plot_cibersortx_results.R
#
# Plots CIBERSORTx "Impute Cell Fractions" results against age.
#
# Input (analysis/data/ ; the results file in analysis/data/Cibersort/)
#   Cibersort/cibersort_results_plotting.txt   results table downloaded from CIBERSORTx
#                            (rename the downloaded file to this name). Columns:
#                            Mixture, one column per cell type, P-value,
#                            Correlation, RMSE
#   sample_metadata.tsv      run, sample_name, sex, wpc, ...
#
# Outputs (Results-presentation/Figures/)
#   cibersortx_fractions_vs_wpc.png   fraction of each cell type vs age
#   cibersortx_fractions_bars.png     stacked fractions per sample, by age
#   cibersortx_fit_vs_wpc.png         goodness of fit per sample vs age
#
# Run from the RStudio project (paths are built with here()).
# =============================================================================

library(here)
library(tidyverse)

data_dir     <- here("analysis", "data")
figure_dir   <- here("Results-presentation", "Figures")
results_file <- file.path(data_dir, "Cibersort", "cibersort_results_plotting.txt")

# Columns CIBERSORTx adds that are not cell types
stat_cols <- c("Mixture", "P-value", "Correlation", "RMSE", "Absolute score (sig.score)")

# ---- Load ---------------------------------------------------------------------
meta <- read_tsv(file.path(data_dir, "sample_metadata.tsv"), show_col_types = FALSE)
res  <- read_tsv(results_file, show_col_types = FALSE)

cell_types <- setdiff(names(res), stat_cols)
message("Cell types: ", paste(cell_types, collapse = ", "))

res <- res %>% rename(run = Mixture) %>% inner_join(meta, by = "run")
stopifnot(nrow(res) > 0)   # fails if sample names don't match metadata$run
message(nrow(res), " samples matched to metadata")

fractions <- res %>%
  pivot_longer(all_of(cell_types), names_to = "cell_type", values_to = "fraction")

# ---- 1. Fraction of each cell type vs age ---------------------------------------
p1 <- ggplot(fractions, aes(wpc, fraction)) +
  geom_point(aes(shape = sex), colour = "grey30", size = 2, alpha = 0.8) +
  geom_smooth(method = "loess", span = 1, se = TRUE, colour = "#2166AC") +
  facet_wrap(~ cell_type) +
  scale_y_continuous(labels = scales::percent) +
  labs(title = "Estimated cell-type composition across development",
       subtitle = "CIBERSORTx (S-mode) with a first-trimester brain single-cell reference (Braun et al. 2023)",
       x = "Age (wpc)", y = "Estimated fraction", shape = "Sex") +
  theme_bw(base_size = 11)
ggsave(file.path(figure_dir, "cibersortx_fractions_vs_wpc.png"), p1,
       width = 11, height = 7, dpi = 300, bg = "white")

# ---- 2. Stacked fractions per sample, ordered by age ---------------------------
sample_order <- res %>% arrange(wpc, run) %>% pull(run)
age_labels   <- setNames(paste0(res$wpc, " wpc"), res$run)

p2 <- fractions %>%
  mutate(run = factor(run, levels = sample_order)) %>%
  ggplot(aes(run, fraction, fill = cell_type)) +
  geom_col(width = 0.9) +
  scale_x_discrete(labels = age_labels) +
  scale_y_continuous(labels = scales::percent, expand = c(0, 0)) +
  labs(x = NULL, y = "Estimated fraction", fill = "Cell type") +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 7))
ggsave(file.path(figure_dir, "cibersortx_fractions_bars.png"), p2,
       width = 11, height = 5, dpi = 300, bg = "white")

# ---- 3. Goodness of fit per sample vs age -----------------------------------------
# Correlation between the observed mixture and the one reconstructed from the
# estimated fractions. Lower values = the reference describes that sample less
# well (expected for ages outside the 5-14 pcw atlas).
p3 <- ggplot(res, aes(wpc, Correlation)) +
  geom_point(aes(shape = sex), size = 2.5) +
  geom_smooth(method = "loess", span = 1, se = FALSE, colour = "#B2182B") +
  labs(title = "CIBERSORTx fit per sample",
       x = "Age (wpc)", y = "Correlation (observed vs reconstructed)", shape = "Sex") +
  theme_bw(base_size = 11)
ggsave(file.path(figure_dir, "cibersortx_fit_vs_wpc.png"), p3,
       width = 7, height = 4.5, dpi = 300, bg = "white")

# ---- Summary: which cell types change with age? -----------------------------------
fractions %>%
  group_by(cell_type) %>%
  summarise(mean_fraction = mean(fraction),
            spearman_rho  = cor(wpc, fraction, method = "spearman"),
            p_value       = cor.test(wpc, fraction, method = "spearman", exact = FALSE)$p.value,
            .groups = "drop") %>%
  mutate(FDR = p.adjust(p_value, "BH")) %>%
  arrange(desc(abs(spearman_rho))) %>%
  print(n = Inf)

message("Figures written to ", figure_dir)

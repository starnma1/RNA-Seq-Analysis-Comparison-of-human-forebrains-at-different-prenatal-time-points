#!/usr/bin/env Rscript
# Run from the project root: Rscript analysis/data-filtering/plot_read_filtering.R
# The input MultiQC HTML retains the FastQC per-sequence quality distributions.
# Outputs: Results-presentation/Figures/data-filtering/01_*.png to 13_*.png
# and 21_*.png; tables are saved under Results-presentation/Tables/data-filtering.
#
# Bars represent individual samples, arranged by WPC and then run ID. The
# quality plot sums all samples and uses Phred score on the x-axis.
# featureCounts multimapper comparisons count alignment records, not reads.
# Plot 08 sums uniquely assigned protein-coding gene counts per sample.

library(here)
library(tidyverse)
library(jsonlite)
library(base64enc)

root <- here()
out_dir <- file.path(root, "Results-presentation", "Figures", "data-filtering")
table_dir <- file.path(root, "Results-presentation", "Tables", "data-filtering")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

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
  arrange(wpc, run)
if (anyNA(metadata$wpc) || anyDuplicated(metadata$run) ||
    anyNA(metadata$sex) || any(!metadata$sex %in% c("female", "male"))) {
  stop("Sample metadata must have unique run IDs, WPC and female/male sex values")
}
max_replicates <- max(count(metadata, wpc)$n)
bar_width <- 0.8 / max_replicates
metadata <- metadata %>%
  group_by(wpc) %>%
  mutate(offset = (row_number() - (n() + 1) / 2) * bar_width,
         calendar_x = wpc + offset) %>%
  ungroup() %>%
  mutate(x = row_number())
age_ticks <- metadata %>% group_by(wpc) %>% summarise(x = mean(x), .groups = "drop")

attach_metadata <- function(data, source) {
  ids <- unique(data$run)
  check_samples(ids, metadata, source)
  left_join(data, metadata, by = "run")
}
age_axis <- function(all_weeks = FALSE) {
  scale_x_continuous(
    breaks = if (all_weeks) 4:20 else age_ticks$x,
    labels = if (all_weeks) 4:20 else age_ticks$wpc,
    limits = if (all_weeks) c(3.5, 20.5) else NULL,
    expand = expansion(mult = c(0.02, 0.02))
  )
}
base_theme <- theme_minimal(base_size = 12) +
  theme(panel.grid.major.x = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "bottom")
save_plot <- function(plot, name, width = 13, height = 6) {
  ggsave(file.path(out_dir, name), plot, width = width, height = height,
         dpi = 180, bg = "white")
}
age_plot <- function(data, y, title, y_label, all_weeks = FALSE,
                     fill_by_sex = FALSE) {
  plot <- ggplot(data, aes(x = if (all_weeks) calendar_x else x, y = {{ y }}))
  if (fill_by_sex) {
    plot <- plot + geom_col(aes(fill = sex),
                            width = if (all_weeks) bar_width * 0.92 else 0.94,
                            colour = if (all_weeks) NA else "white",
                            linewidth = 0.15) +
      scale_fill_manual(name = "Sex",
                        values = c(female = "#D83C85", male = "#2465B1"),
                        labels = c(female = "Female", male = "Male"))
  } else {
    plot <- plot + geom_col(
      width = if (all_weeks) bar_width * 0.92 else 0.94,
      fill = "#4682B4", colour = if (all_weeks) NA else "white",
      linewidth = 0.15
    )
  }
  plot +
    age_axis(all_weeks) +
    labs(title = title, x = "Weeks post-conception (WPC)", y = y_label) +
    base_theme
}

fastqc <- read_tsv(input("library_qc", "multiqc", "fastq_qc_report_data",
                         "multiqc_fastqc.txt"), show_col_types = FALSE) %>%
  transmute(run = run_id(Sample), reads = `Total Sequences`,
            unique_pct = total_deduplicated_percentage)
check_samples(fastqc$run, metadata, "FastQC summary")
if (anyNA(fastqc) || any(fastqc$reads <= 0) ||
    any(fastqc$unique_pct < 0 | fastqc$unique_pct > 100)) {
  stop("Invalid FastQC sequence totals or deduplication percentages")
}
fastqc <- attach_metadata(fastqc, "FastQC summary")

save_plot(age_plot(fastqc, reads, "Total sequenced reads",
                   "Reads", all_weeks = TRUE, fill_by_sex = TRUE) +
            scale_y_continuous(labels = scales::label_number(scale = 1e-6,
                                                              suffix = "M")),
          "01_total_reads.png")
save_plot(age_plot(fastqc, unique_pct, "FastQC estimated sequence diversity",
                   "Deduplicated sequences (%)") +
            scale_y_continuous(limits = c(0, 100)) +
            labs(subtitle = "FastQC estimated percentage remaining after deduplication"),
          "02_fastqc_diversity.png")

star_fields <- c(
  "Uniquely mapped" = "Uniquely mapped reads number",
  "Multiple loci" = "Number of reads mapped to multiple loci",
  "Too many loci" = "Number of reads mapped to too many loci",
  "Unmapped: too many mismatches" = "Number of reads unmapped: too many mismatches",
  "Unmapped: too short" = "Number of reads unmapped: too short",
  "Unmapped: other" = "Number of reads unmapped: other"
)
read_star <- function(run) {
  dirs <- list.dirs(file.path(root, "alignment", "mapping"),
                    recursive = FALSE, full.names = TRUE)
  dir <- dirs[run_id(basename(dirs)) == run]
  if (length(dir) != 1L) stop("Expected one STAR directory for ", run)
  path <- file.path(dir, "Log.final.out")
  if (!file.exists(path)) stop("Missing STAR log: ", path)
  lines <- readLines(path, warn = FALSE)
  fields <- str_split_fixed(lines, "\\|", 2)
  keys <- trimws(fields[, 1])
  needed <- c("Number of input reads", unname(star_fields))
  if (any(vapply(needed, function(key) sum(keys == key) != 1L, logical(1)))) {
    stop("Missing or repeated STAR metrics in ", path)
  }
  values <- suppressWarnings(as.numeric(trimws(fields[match(needed, keys), 2])))
  if (anyNA(values) || any(values < 0) || values[1] != sum(values[-1])) {
    stop("Invalid or non-exhaustive STAR read counts in ", path)
  }
  tibble(run = run, category = names(star_fields),
         pct = 100 * values[-1] / values[1])
}
star <- map_dfr(metadata$run, read_star) %>%
  attach_metadata("STAR logs") %>%
  mutate(category = factor(category, levels = rev(names(star_fields))))
lowest_unique <- star %>%
  filter(category == "Uniquely mapped") %>%
  slice_min(pct, n = 1, with_ties = FALSE)
save_plot(
  ggplot(star, aes(x, pct, fill = category)) +
    geom_col(width = 0.94, colour = "white", linewidth = 0.15) +
    geom_hline(yintercept = lowest_unique$pct, linetype = "dotted",
               linewidth = 0.5) +
    annotate("text", x = lowest_unique$x, y = lowest_unique$pct,
             label = sprintf("%.1f%%", lowest_unique$pct),
             vjust = -0.6, size = 2.5) +
    age_axis() + scale_y_continuous(expand = c(0, 0)) +
    coord_cartesian(ylim = c(0, 100)) +
    scale_fill_manual(values = c("Uniquely mapped" = "#4682B4",
      "Multiple loci" = "#80B6E9", "Too many loci" = "#F5A45D",
      "Unmapped: too many mismatches" = "#DD7182",
      "Unmapped: too short" = "#C70831", "Unmapped: other" = "#93649B"),
      drop = FALSE, breaks = names(star_fields)) +
    labs(title = "STAR alignment outcomes", x = "Weeks post-conception (WPC)",
         y = "Input reads (%)", fill = NULL) + base_theme,
  "03_star_alignment.png")

read_fc_summary <- function(mode) {
  data <- read_tsv(input("quantification", "Output",
                         paste0("featurecounts_summary_", mode, ".tsv")),
                   show_col_types = FALSE)
  if (anyDuplicated(data$Status)) stop("Repeated featureCounts status in ", mode)
  ids <- run_id(names(data)[-1])
  check_samples(ids, metadata, paste("featureCounts", mode))
  names(data)[-1] <- ids
  data %>% pivot_longer(-Status, names_to = "run", values_to = "records")
}
unique_fc <- read_fc_summary("unique")
multiple_fc <- read_fc_summary("multiple")
if (anyNA(unique_fc$records) || anyNA(multiple_fc$records) ||
    any(unique_fc$records < 0) || any(multiple_fc$records < 0)) {
  stop("Invalid featureCounts summary records")
}
unique_status <- unique_fc %>%
  group_by(Status) %>% filter(any(records > 0)) %>% ungroup() %>%
  attach_metadata("unique featureCounts summary") %>%
  mutate(category = recode(Status, Assigned = "Assigned",
                           Unassigned_MultiMapping = "Unassigned: multi-mapping",
                           Unassigned_NoFeatures = "Unassigned: no features",
                           Unassigned_Ambiguity = "Unassigned: ambiguity",
                           .default = Status))
fc_levels <- c("Assigned", "Unassigned: multi-mapping",
               "Unassigned: no features", "Unassigned: ambiguity")
extra_status <- setdiff(unique(unique_status$category), fc_levels)
if (length(extra_status)) {
  stop("Unexpected non-zero featureCounts statuses: ", paste(extra_status, collapse = ", "))
}
unique_status$category <- factor(unique_status$category, levels = rev(fc_levels))
unique_status <- unique_status %>%
  group_by(run) %>%
  mutate(pct = 100 * records / sum(records)) %>%
  ungroup()
unique_status_totals <- unique_status %>%
  group_by(run) %>%
  summarise(pct = sum(pct), .groups = "drop")
if (any(!is.finite(unique_status$pct)) ||
    any(abs(unique_status_totals$pct - 100) > 1e-8)) {
  stop("Unique-mode featureCounts percentages must sum to 100 per sample")
}
assigned_status <- unique_status %>%
  filter(category == "Assigned") %>%
  mutate(label_y = pct * 0.86, label = sprintf("%.1f%%", pct))
save_plot(
  ggplot(unique_status, aes(x, pct, fill = category)) +
    geom_col(width = 0.94, colour = "white", linewidth = 0.15) +
    geom_text(data = assigned_status,
              aes(x = x, y = label_y, label = label),
              inherit.aes = FALSE, colour = "#1F2933",
              fontface = "bold", size = 2.5) +
    age_axis() +
    scale_y_continuous(expand = c(0, 0)) +
    coord_cartesian(ylim = c(0, 100)) +
    scale_fill_manual(values = c("Assigned" = "#80B6E9",
      "Unassigned: multi-mapping" = "#F35053",
      "Unassigned: no features" = "#48484E",
      "Unassigned: ambiguity" = "#F5A45D"), breaks = fc_levels) +
    labs(title = "featureCounts assignments: unique-read mode",
         subtitle = "Percent of sample records; multimapping records are unassigned",
         x = "Weeks post-conception (WPC)", y = "Input records (%)", fill = NULL) +
    base_theme, "04_featurecounts_assignments.png")

# The difference between modes isolates the fate of the records rejected as
# multimapping in unique-read mode. Ambiguous records overlap multiple genes.
multimap <- full_join(unique_fc, multiple_fc, by = c("run", "Status"),
                      suffix = c("_unique", "_multiple"))
if (anyNA(multimap) || any(multimap$records_multiple[
    multimap$Status == "Unassigned_MultiMapping"] != 0)) {
  stop("Incompatible featureCounts summaries")
}
multimap_totals <- multimap %>%
  filter(Status == "Unassigned_MultiMapping") %>%
  transmute(run, total = records_unique)
multimap <- multimap %>%
  filter(Status != "Unassigned_MultiMapping") %>%
  mutate(records = records_multiple - records_unique)
if (any(multimap$records < 0)) stop("Negative multimapper category difference")
multimap_check <- multimap %>% group_by(run) %>% summarise(total = sum(records))
if (!identical(arrange(multimap_totals, run), arrange(multimap_check, run)) ||
    any(multimap_totals$total <= 0)) {
  stop("Multimapper category differences do not match unique-mode rejections")
}
unexpected <- multimap %>%
  filter(records > 0, !Status %in% c("Assigned", "Unassigned_NoFeatures",
                                      "Unassigned_Ambiguity"))
if (nrow(unexpected)) stop("Unexpected multimapper outcomes: ",
                           paste(unique(unexpected$Status), collapse = ", "))
multimap <- multimap %>%
  filter(Status %in% c("Assigned", "Unassigned_NoFeatures", "Unassigned_Ambiguity")) %>%
  left_join(multimap_totals, by = "run") %>%
  attach_metadata("multimapper differences") %>%
  mutate(category = recode(Status, Assigned = "Assigned to a gene",
    Unassigned_Ambiguity = "Ambiguous gene overlap",
    Unassigned_NoFeatures = "No feature overlap"),
    category = factor(category, levels = rev(c("Assigned to a gene",
      "Ambiguous gene overlap", "No feature overlap"))))
assigned_multimap <- multimap %>%
  filter(Status == "Assigned") %>%
  mutate(label = paste0(round(100 * records / total), "%"))
save_plot(
  ggplot(multimap, aes(x, records, fill = category)) +
    geom_col(width = 0.94, colour = "white", linewidth = 0.15) +
    geom_text(data = assigned_multimap, aes(x = x, y = total, label = label),
              inherit.aes = FALSE, vjust = -0.5, size = 2.7) +
    age_axis() +
    scale_y_continuous(labels = scales::label_number(scale = 1e-6, suffix = "M"),
                       expand = expansion(mult = c(0, 0.12))) +
    scale_fill_manual(values = c("Assigned to a gene" = "#80B6E9",
      "Ambiguous gene overlap" = "#F5A45D", "No feature overlap" = "#48484E"),
      breaks = c("Assigned to a gene", "Ambiguous gene overlap", "No feature overlap")) +
    labs(title = "Fate of multi-mapping records excluded in unique-read mode",
         subtitle = paste("Same records as 'Unassigned: multi-mapping' in plot 04;",
                          "labels show the % assigned in the multimapper run"),
         x = "Weeks post-conception (WPC)", y = "Alignment records",
         caption = "Records are alignments, not distinct reads.",
         fill = NULL) + base_theme, "05_multimapping_gene_overlap.png")

genes <- read_csv(input("quantification", "Output", "gene_counts_annotated_unique.csv"),
                  show_col_types = FALSE)
if (!all(c("gene_id", "gene_biotype") %in% names(genes)) ||
    anyNA(genes$gene_id) || anyDuplicated(genes$gene_id)) {
  stop("Invalid annotated gene table")
}
sample_cols <- setdiff(names(genes), c("gene_id", "gene_name", "gene_biotype", "gene_length"))
check_samples(run_id(sample_cols), metadata, "annotated unique gene counts")
counts <- as.matrix(genes[, sample_cols])
if (!is.numeric(counts) || anyNA(counts) || any(counts < 0)) {
  stop("Invalid annotated gene counts")
}
colnames(counts) <- run_id(sample_cols)
is_pc <- !is.na(genes$gene_biotype) & genes$gene_biotype == "protein_coding"
if (!any(is_pc)) stop("No protein-coding genes found")
gene_totals <- tibble(run = colnames(counts), protein = colSums(counts[is_pc, , drop = FALSE]),
                      other = colSums(counts[!is_pc, , drop = FALSE])) %>%
  attach_metadata("annotated gene counts")
assigned <- unique_fc %>% filter(Status == "Assigned") %>% select(run, records)
if (nrow(assigned) != nrow(metadata) ||
    any(gene_totals$protein + gene_totals$other !=
        assigned$records[match(gene_totals$run, assigned$run)])) {
  stop("Annotated gene counts do not match unique featureCounts assignments")
}
protein_read_summary <- gene_totals %>%
  group_by(wpc) %>%
  summarise(
    samples = n(),
    female = sum(sex == "female"),
    male = sum(sex == "male"),
    minimum_unique_protein_reads = min(protein),
    .groups = "drop"
  ) %>%
  arrange(wpc)
write_tsv(protein_read_summary,
          file.path(table_dir, "protein_coding_read_summary.tsv"))
summary_grob <- gridExtra::tableGrob(
  protein_read_summary %>%
    transmute(
      WPC = wpc,
      Samples = samples,
      Female = female,
      Male = male,
      `Minimum uniquely assigned protein-coding reads (M)` =
        scales::number(minimum_unique_protein_reads / 1e6, accuracy = 0.1,
                       suffix = "M")
    ),
  rows = NULL,
  theme = gridExtra::ttheme_minimal(base_size = 11)
)
ggsave(
  file.path(table_dir, "protein_coding_read_summary.png"),
  summary_grob,
  width = grid::convertWidth(sum(summary_grob$widths), "in",
                             valueOnly = TRUE) + 0.4,
  height = grid::convertHeight(sum(summary_grob$heights), "in",
                               valueOnly = TRUE) + 0.4,
  dpi = 300, bg = "white"
)
gene_stack <- gene_totals %>%
  pivot_longer(c(protein, other), names_to = "category", values_to = "reads") %>%
  mutate(category = factor(category, levels = c("other", "protein"),
    labels = c("Other or unannotated biotype", "Protein-coding")))
save_plot(
  ggplot(gene_stack, aes(x, reads, fill = category)) +
    geom_col(width = 0.94, colour = "white", linewidth = 0.15) + age_axis() +
    scale_y_continuous(labels = scales::label_number(scale = 1e-6, suffix = "M")) +
    scale_fill_manual(values = c("Protein-coding" = "#80B6E9",
                                  "Other or unannotated biotype" = "#48484E"),
                      breaks = c("Protein-coding", "Other or unannotated biotype")) +
    labs(title = "Uniquely assigned reads by gene biotype",
         x = "Weeks post-conception (WPC)", y = "Assigned reads", fill = NULL) +
    base_theme, "06_unique_gene_biotypes.png")

html <- paste(readLines(input("library_qc", "multiqc", "fastq_qc_report.html"),
                        warn = FALSE, encoding = "UTF-8"), collapse = "\n")
payload <- regmatches(html, regexec(
  '<script type="text/plain" id="mqc_compressed_plotdata">([^<]+)</script>', html))[[1]]
if (length(payload) != 2) stop("MultiQC compressed plot data not found in report")
plot_data <- jsonlite::fromJSON(rawToChar(memDecompress(base64enc::base64decode(payload[2]),
                                                        type = "gzip")),
                                simplifyVector = FALSE)
lines <- plot_data$fastqc_per_sequence_quality_scores_plot$datasets[[1]]$lines
if (is.null(lines) || !length(lines)) stop("FastQC quality distributions missing from MultiQC")
check_samples(vapply(lines, function(line) run_id(line$name), character(1)),
              metadata, "FastQC quality distributions")
quality <- map_dfr(lines, function(line) {
  pairs <- do.call(rbind, lapply(line$pairs, unlist))
  if (!is.numeric(pairs) || ncol(pairs) != 2 || anyNA(pairs) || any(pairs < 0)) {
    stop("Invalid FastQC quality distribution for ", line$name)
  }
  tibble(run = run_id(line$name), phred = pairs[, 1], reads = pairs[, 2])
}) %>% attach_metadata("FastQC quality distributions")
quality_totals <- quality %>% group_by(run) %>% summarise(reads = sum(reads))
if (any(quality_totals$reads != fastqc$reads[match(quality_totals$run, fastqc$run)])) {
  stop("FastQC quality distributions do not sum to sequence totals")
}
quality_sum <- quality %>%
  group_by(phred) %>%
  summarise(reads = sum(reads), .groups = "drop")
quality_pct_29 <- 100 * sum(quality_sum$reads[quality_sum$phred >= 29]) /
  sum(quality_sum$reads)
quality_sample_means <- quality %>%
  group_by(run) %>%
  summarise(mean_phred = sum(phred * reads) / sum(reads), .groups = "drop")
lowest_sample_mean <- min(quality_sample_means$mean_phred)
save_plot(
  ggplot(quality_sum, aes(phred, reads)) +
    annotate("rect", xmin = -Inf, xmax = 20, ymin = -Inf, ymax = Inf,
             fill = "#E74C3C", alpha = 0.22) +
    annotate("rect", xmin = 20, xmax = 28, ymin = -Inf, ymax = Inf,
             fill = "#F1C40F", alpha = 0.22) +
    annotate("rect", xmin = 28, xmax = Inf, ymin = -Inf, ymax = Inf,
             fill = "#2ECC40", alpha = 0.22) +
    geom_col(width = 0.9, fill = "#4682B4") +
    scale_y_continuous(labels = scales::label_number(scale = 1e-6, suffix = "M")) +
    labs(title = "FastQC per-sequence quality scores",
         subtitle = sprintf(paste0("Read counts summed across %d samples; %.2f%% have mean Phred >= 29",
                                   "\nLowest sample-average Phred: %.2f"),
                            nrow(metadata), quality_pct_29, lowest_sample_mean),
         x = "Mean sequence quality (Phred score)", y = "Reads") +
    base_theme, "07_fastqc_quality_scores.png")

save_plot(age_plot(gene_totals, protein, "Uniquely assigned protein-coding gene counts",
                   "Assigned reads") +
            scale_y_continuous(labels = scales::label_number(scale = 1e-6,
                                                              suffix = "M")),
          "08_protein_coding_counts.png")

protein_gene_counts <- rowSums(counts[is_pc, , drop = FALSE])
bin_width <- 100000
bin_min <- min(protein_gene_counts)
bin_starts <- seq(bin_min, max(protein_gene_counts), by = bin_width)
gene_bins <- tibble(bin = seq_along(bin_starts) - 1L, start = bin_starts) %>%
  left_join(
    tibble(bin = floor((protein_gene_counts - bin_min) / bin_width)) %>%
      count(bin, name = "genes"),
    by = "bin"
  ) %>%
  mutate(genes = replace_na(genes, 0L))
if (sum(gene_bins$genes) != length(protein_gene_counts)) {
  stop("Protein-coding gene histogram does not include every gene")
}
save_plot(
  ggplot(gene_bins, aes(x = start + bin_width / 2, y = genes)) +
    geom_col(width = bin_width * 0.94, fill = "#4682B4") +
    geom_text(aes(label = if_else(genes > 0, scales::comma(genes), "")),
              vjust = -0.5, size = 2.5) +
    scale_x_continuous(breaks = seq(bin_min, tail(bin_starts, 1) + bin_width,
                                    by = 5 * bin_width),
                       labels = scales::label_number(scale = 1e-6, suffix = "M")) +
    scale_y_continuous(trans = "log1p",
                       breaks = c(0, 10^(0:ceiling(log10(max(gene_bins$genes))))),
                       labels = scales::label_comma(),
                       expand = expansion(mult = c(0, 0.12))) +
    labs(title = "Distribution of protein-coding gene counts",
         subtitle = "Uniquely assigned reads summed across samples; bins of 100,000",
         x = "Total assigned reads per gene", y = "Number of genes (log1p scale)") +
    base_theme, "09_protein_coding_gene_count_distribution.png")

analysis_metadata <- read_tsv(input("analysis", "data", "sample_metadata.tsv"),
                              show_col_types = FALSE)
check_samples(analysis_metadata$run, metadata, "analysis sample metadata")
if (anyNA(analysis_metadata$wpc) ||
    any(analysis_metadata$wpc != metadata$wpc[match(analysis_metadata$run, metadata$run)])) {
  stop("Analysis and raw sample metadata disagree on WPC")
}
protein_counts <- as.matrix(read.csv(input("analysis", "data", "protein_coding_counts.csv"),
                                     row.names = 1, check.names = FALSE))
check_samples(colnames(protein_counts), metadata, "protein-coding count matrix")
if (!is.numeric(protein_counts) || anyNA(protein_counts) || any(protein_counts < 0)) {
  stop("Invalid protein-coding count matrix")
}
protein_counts <- protein_counts[, analysis_metadata$run, drop = FALSE]
design <- cbind(Intercept = 1, splines::ns(analysis_metadata$wpc, df = 3))
keep <- edgeR::filterByExpr(edgeR::DGEList(protein_counts), design = design)
if (!any(keep)) stop("No protein-coding genes passed edgeR filtering")
filtered_genes <- tibble(run = colnames(protein_counts),
                         detected = colSums(protein_counts[keep, , drop = FALSE] > 0)) %>%
  attach_metadata("edgeR-filtered protein-coding counts")
save_plot(age_plot(filtered_genes, detected, "edgeR-filtered protein-coding genes",
                   "Number of genes") +
            scale_y_continuous(labels = scales::label_comma()) +
            labs(subtitle = paste("Genes passing filterByExpr across samples and",
                                  "having at least one uniquely assigned read in the sample")),
          "10_detected_protein_coding_genes.png")

pca_counts <- as.matrix(read.csv(input("analysis", "data", "plotting_counts.csv"),
                                 row.names = 1, check.names = FALSE))
check_samples(colnames(pca_counts), metadata, "PCA count matrix")
if (!is.numeric(pca_counts) || anyNA(pca_counts) || any(pca_counts < 0) ||
    nrow(pca_counts) < 500) {
  stop("PCA requires at least 500 genes with valid counts")
}
pca_counts <- pca_counts[, analysis_metadata$run, drop = FALSE]
vst_counts <- DESeq2::vst(pca_counts)
gene_variance <- apply(vst_counts, 1, var)
if (any(!is.finite(gene_variance)) || sum(gene_variance > 0) < 500) {
  stop("PCA requires at least 500 genes with nonzero finite variance")
}
top_genes <- order(gene_variance, decreasing = TRUE)[seq_len(500)]
pca <- prcomp(t(vst_counts[top_genes, , drop = FALSE]))
variance_pct <- 100 * pca$sdev[1:2]^2 / sum(pca$sdev^2)
pca_scores <- tibble(run = rownames(pca$x), PC1 = pca$x[, 1], PC2 = pca$x[, 2]) %>%
  attach_metadata("PCA scores") %>%
  left_join(select(fastqc, run, reads), by = "run")
if (anyNA(pca_scores$reads)) stop("Missing FastQC read totals for PCA samples")
pc_labels <- sprintf("PC%d (%.1f%% variance)", 1:2, variance_pct)
pca_subtitle <- "Variance-stabilized counts; 500 most variable protein-coding genes"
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
save_plot(
  ggplot(pca_scores, aes(PC1, PC2, colour = sex, alpha = reads)) +
    geom_point(size = 3.5) +
    sex_depth_scales() +
    labs(title = "PCA of protein-coding gene expression",
         subtitle = paste(pca_subtitle, "\nDarker points indicate greater read depth"),
         x = pc_labels[1], y = pc_labels[2]) +
    base_theme, "11_protein_coding_pca.png", width = 9)

pc_age_plot <- function(component, title, filename) {
  save_plot(
    ggplot(pca_scores, aes(x = wpc, y = .data[[component]])) +
      geom_hline(yintercept = 0, colour = "grey65", linewidth = 0.4) +
      geom_point(size = 3, alpha = 0.85, colour = "#4682B4") +
      scale_x_continuous(breaks = sort(unique(metadata$wpc))) +
      labs(title = title, subtitle = pca_subtitle,
           x = "Weeks post-conception (WPC)",
           y = pc_labels[match(component, c("PC1", "PC2"))]) +
      base_theme, filename
  )
}
pc_age_plot("PC1", "PC1 by developmental age", "12_pc1_vs_wpc.png")
pc_age_plot("PC2", "PC2 by developmental age", "13_pc2_vs_wpc.png")

if (nrow(metadata) != 32L) {
  stop("Sample-correlation heatmap requires all 32 samples")
}
replicate_counts <- count(metadata, wpc)
single_replicate_weeks <- replicate_counts %>%
  filter(n == 1) %>%
  pull(wpc)
if (!setequal(single_replicate_weeks, c(10, 12, 18))) {
  stop("Expected single-replicate weeks 10, 12, and 18 WPC")
}

# Normalize using all protein-coding genes, then correlate only the genes that
# passed the same edgeR expression filter used above.
protein_dge <- edgeR::DGEList(protein_counts)
protein_dge <- edgeR::normLibSizes(protein_dge, method = "TMM")
log_cpm <- edgeR::cpm(protein_dge, log = TRUE, prior.count = 2)[
  keep, metadata$run, drop = FALSE
]
sample_sd <- apply(log_cpm, 2, stats::sd)
if (nrow(log_cpm) == 0L || any(!is.finite(log_cpm)) ||
    any(!is.finite(sample_sd)) || any(sample_sd == 0)) {
  stop("Filtered protein-coding log2-CPM must have finite, nonzero sample variance")
}
correlation_matrix <- stats::cor(log_cpm, method = "pearson")
sample_order <- metadata %>%
  arrange(wpc, run) %>%
  pull(run)
correlation_matrix <- correlation_matrix[sample_order, sample_order, drop = FALSE]
correlation_limits <- c(min(correlation_matrix), 1)
correlation_breaks <- seq(ceiling(correlation_limits[1] * 10) / 10, 1, by = 0.1)
correlation_data <- as.data.frame(as.table(correlation_matrix)) %>%
  rename(sample_x = Var1, sample_y = Var2, correlation = Freq)
sample_labels <- setNames(
  paste0(metadata$run, " (", metadata$wpc, " WPC)"),
  metadata$run
)

save_plot(
  ggplot(correlation_data, aes(sample_x, sample_y, fill = correlation)) +
    geom_tile(colour = "white", linewidth = 0.15) +
    geom_text(aes(label = sprintf("%.2f", correlation)), size = 2.1) +
    scale_x_discrete(position = "top", limits = sample_order,
                     labels = sample_labels, expand = expansion(add = 0)) +
    scale_y_discrete(limits = rev(sample_order),
                     labels = sample_labels[rev(sample_order)],
                     expand = expansion(add = 0)) +
    scale_fill_gradient(low = "#F7FBFF", high = "#6BAED6",
                        limits = correlation_limits,
                        breaks = correlation_breaks,
                        labels = scales::label_number(accuracy = 0.1),
                        name = "Pearson r") +
    coord_fixed() +
    labs(title = "Pairwise sample correlations",
         subtitle = paste("TMM-normalized log2-CPM of edgeR-filtered protein-coding genes;",
                          "32 samples ordered by WPC"),
         x = NULL, y = NULL) +
    base_theme +
    theme(axis.text.x = element_text(angle = 90, hjust = 0, vjust = 0.5, size = 6),
          axis.text.y = element_text(size = 6),
          axis.ticks = element_blank(),
          panel.grid = element_blank()),
  "21_protein_coding_sample_correlations.png", width = 15, height = 14
)

replicate_samples <- metadata %>%
  filter(wpc %in% replicate_counts$wpc[replicate_counts$n > 1])
replicate_groups <- split(replicate_samples$run, replicate_samples$wpc)
same_week_correlations <- purrr::imap_dfr(replicate_groups, function(runs, week) {
  purrr::map_dfr(runs, function(run) {
    peers <- setdiff(runs, run)
    tibble(
      run = run,
      wpc = as.integer(week),
      comparison = "same_week_replicates",
      comparison_wpc = as.integer(week),
      comparator_count = length(peers),
      comparison_run = NA_character_,
      median_pearson_r = median(correlation_matrix[run, peers]),
      pearson_r = NA_real_
    )
  })
}
)

observed_weeks <- sort(unique(metadata$wpc))
single_samples <- metadata %>% filter(wpc %in% single_replicate_weeks)
adjacent_week_correlations <- purrr::map_dfr(
  seq_len(nrow(single_samples)),
  function(i) {
    sample <- single_samples[i, ]
    previous_weeks <- observed_weeks[observed_weeks < sample$wpc]
    next_weeks <- observed_weeks[observed_weeks > sample$wpc]
    if (!length(previous_weeks) || !length(next_weeks)) {
      stop("Single-replicate week ", sample$wpc,
           " requires an earlier and later sampled week")
    }
    adjacent_weeks <- c(max(previous_weeks), min(next_weeks))
    purrr::map_dfr(adjacent_weeks, function(adjacent_wpc) {
      adjacent_runs <- metadata$run[metadata$wpc == adjacent_wpc]
      tibble(
        run = sample$run,
        wpc = sample$wpc,
        comparison = "adjacent_week",
        comparison_wpc = adjacent_wpc,
        comparator_count = length(adjacent_runs),
        comparison_run = adjacent_runs,
        median_pearson_r = NA_real_,
        pearson_r = unname(correlation_matrix[sample$run, adjacent_runs])
      )
    })
  })
correlation_summary <- bind_rows(same_week_correlations,
                                 adjacent_week_correlations) %>%
  arrange(wpc, run, comparison_wpc, comparison_run)
summary_path <- file.path(table_dir, "21_sample_correlation_summary.tsv")
write_tsv(correlation_summary, summary_path)
print(correlation_summary, n = Inf)

wpc_correlations <- purrr::map_dfr(observed_weeks, function(week) {
  runs <- metadata$run[metadata$wpc == week]
  if (length(runs) > 1L) {
    within_week <- correlation_matrix[runs, runs, drop = FALSE]
    pairwise_correlations <- within_week[lower.tri(within_week)]
    tibble(
      wpc = week,
      comparison = "Biological Replicates",
      median_pearson_r = median(pairwise_correlations)
    )
  } else {
    adjacent <- filter(adjacent_week_correlations, wpc == week)
    if (!nrow(adjacent)) {
      stop("No adjacent-week correlations available for WPC ", week)
    }
    tibble(
      wpc = week,
      comparison = "Adjacent weeks",
      median_pearson_r = median(adjacent$pearson_r)
    )
  }
})
if (nrow(wpc_correlations) != length(observed_weeks) ||
    any(!is.finite(wpc_correlations$median_pearson_r))) {
  stop("WPC median correlations must be finite and include every observed week")
}
wpc_correlation_path <- file.path(table_dir, "minimum_sample_correlation_by_wpc.tsv")
write_tsv(
  wpc_correlations,
  wpc_correlation_path
)
wpc_correlation_grob <- gridExtra::tableGrob(
  wpc_correlations %>%
    transmute(
      WPC = wpc,
      `Compared with` = comparison,
      `Median Pearson r` = scales::number(median_pearson_r, accuracy = 0.01)
    ),
  rows = NULL,
  theme = gridExtra::ttheme_minimal(base_size = 11)
)
wpc_correlation_image <- file.path(
  table_dir, "minimum_sample_correlation_by_wpc.png"
)
ggsave(
  wpc_correlation_image,
  wpc_correlation_grob,
  width = grid::convertWidth(sum(wpc_correlation_grob$widths), "in",
                             valueOnly = TRUE) + 0.4,
  height = grid::convertHeight(sum(wpc_correlation_grob$heights), "in",
                               valueOnly = TRUE) + 0.4,
  dpi = 300, bg = "white"
)
print(wpc_correlations)
message("Saved fourteen plots (01-13, 21) to ", out_dir)
message("Saved sample-correlation summary to ", summary_path)
message("Saved WPC correlation table to ", wpc_correlation_image)

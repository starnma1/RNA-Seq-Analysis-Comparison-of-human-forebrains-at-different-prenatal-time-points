# Human prenatal forebrain development: RNA-seq across 4–20 weeks post-conception

This project re-analyses bulk RNA-seq of the developing human forebrain from Cardoso-Moreira *et al.* (2019, *Nature*), ArrayExpress [E-MTAB-6814](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-6814). It takes 32 prenatal samples from raw reads to gene counts, then asks which genes change in expression as the forebrain develops, what biological processes they represent, and how much of that change reflects a shift in cell-type composition.

Age is treated as a continuous variable. Each gene gets a smooth expression trajectory (a natural cubic spline in edgeR, with sex as a covariate); genes whose trajectory is not flat and that the curve describes well are called age-varying, grouped by the shape of their trajectory, and tested for GO and MSigDB enrichment. Cell-type composition is estimated with CIBERSORTx using a first-trimester human brain single-cell reference.

**Main findings**

- Most protein-coding genes change with age: in the current run, 9,770 of 15,578 tested genes are age-varying (FDR < 0.05 and R² ≥ 0.3).
- Genes that fall with age are enriched for cell division and DNA replication; genes that rise are enriched for synapse assembly and synaptic signalling. The six trajectory clusters form a sequence from proliferation and biosynthesis, through oxidative phosphorylation, to neurite growth and synapse formation.
- CIBERSORTx shows the matching shift in composition: radial glia make up about half of the 4–5 wpc samples, neuronal intermediate progenitors and neuroblasts peak around 7–11 wpc, and neurons dominate from about 12 wpc. Early samples also contain a sizeable fibroblast-like (meningeal/mesenchymal) fraction.
- The composition shift and age are almost collinear (progenitor fraction: Spearman ρ with age = −0.93, 91% of its variance explained by age). Adjusting the age model for composition therefore cannot separate composition from within-cell regulation in these bulk data, and the analysis stops there.

------------------------------------------------------------------------

## Contents

- [Data](#data)
- [Pipeline overview](#pipeline-overview)
- [Folder layout](#folder-layout)
- [Setup](#setup)
- [Running the pipeline](#running-the-pipeline)
- [Methods summary](#methods-summary)
- [Outputs](#outputs)
- [Known issues](#known-issues)
- [References](#references)

------------------------------------------------------------------------

## Data {#data}

|  |  |
|----|----|
| Source | ArrayExpress E-MTAB-6814 (raw reads from ENA) |
| Tissue | Prenatal forebrain (prenatally this includes the midbrain; some samples are labelled "Brain") |
| Samples | 32 runs: 11 female, 21 male |
| Ages | 13 time points from 4 to 20 weeks post-conception (wpc); all three 4 wpc samples are male |
| Library | TruSeq stranded mRNA (poly-A), reverse-stranded, single-end ~100 nt |
| Depth | 17–45 M reads per sample |

The sample sheet is `raw/samples.tsv` (run, sample name, BioSample, wpc, sex). Ages in the sample names are given as weeks (e.g. `11w`) or Carnegie stages (e.g. `CS21`); the `wpc` column holds the converted age used in all analyses. Samples per time point are in `analysis/data/sample_summary.tsv`.

------------------------------------------------------------------------

## Pipeline overview {#pipeline-overview}

``` mermaid
flowchart LR
  A[Download FASTQs<br/>ENA] --> B[Read QC<br/>FastQC + MultiQC]
  A --> D[Align<br/>STAR]
  C[Reference<br/>hg38 + GENCODE v50] --> D
  D --> E[Count reads per gene<br/>featureCounts]
  E --> F[Metadata, QC,<br/>PCA, heatmap]
  E --> G[Spline DE<br/>edgeR]
  G --> H[Trajectory clusters<br/>k-means]
  H --> I[GO / MSigDB<br/>enrichment]
  E --> J[Deconvolution<br/>CIBERSORTx]
  S[First-trimester brain<br/>scRNA-seq atlas] --> J
```

| Step | Runs on | Script(s) | Main output |
|----|----|----|----|
| 0\. Install preprocessing environment | Euler (Slurm) | `preprocessing/scripts/submit-install.sh` | Pixi environment in `preprocessing/.pixi/` |
| 1\. Download reads + metadata | Euler | `preprocessing/scripts/raw/download-fastq.sh` | `raw/fastq/*.fastq.gz`, `raw/samples.tsv`, `raw/ena/` |
| 2\. Read quality control | Euler (Slurm) | `preprocessing/scripts/qc/submit-fastqc.sh`, `submit-multiqc.sh` | `library_qc/multiqc/` report |
| 3\. Reference genome + STAR index | Euler (Slurm) | `preprocessing/scripts/reference/download-genome.sh`, `download-gtf.sh`, `submit-build-index.sh` | `index/star-index/` |
| 4\. Alignment | Euler (Slurm) | `preprocessing/scripts/alignment/submit-align-fastq.sh` | `alignment/mapping/<sample>/` (BAM + `Log.final.out`) |
| 5\. Gene counting | Euler (Slurm) | `preprocessing/scripts/counting/submit-feature-counting.sh` | `quantification/Output/gene_counts_*` |
| 6–15\. R analysis | Local R | `analysis/run_all.R` (see below) | `analysis/data/`, `Results-presentation/` |
| 16–18\. Deconvolution | Local R, Colab, CIBERSORTx website | `analysis/cibersortx/` | `analysis/data/Cibersort/`, `cibersortx_*.png` |

------------------------------------------------------------------------

## Folder layout {#folder-layout}

```         
.
├── raw/                        Sample sheet and ENA metadata (FASTQs not tracked)
├── preprocessing/              Everything that runs on Euler
│   ├── pixi.toml, pixi.lock    Preprocessing environment (STAR, samtools, FastQC, MultiQC, R + Rsubread)
│   ├── pixi.sh                 Runs a command inside that environment
│   ├── scripts/                raw/, qc/, reference/, alignment/, counting/ Slurm jobs
│   └── tests/                  Workflow tests
├── library_qc/                 FastQC/MultiQC output
├── index/                      Reference genome, GTF and STAR index (not tracked);
│                               gene_chromosomes.tsv (gene ID -> chromosome) is tracked
├── alignment/mapping/<sample>/ STAR output per sample (only Log.final.out is tracked)
├── quantification/Output/      featureCounts matrices and summaries
├── analysis/
│   ├── data/                   Sample metadata, count matrices, gene annotation
│   │   └── Cibersort/          CIBERSORTx mixture, single-cell reference and results
│   ├── data-pre-processing/    Builds the protein-coding count matrices
│   ├── exploratory/            01–05: metadata, read assignment, PCA, sex check, heatmap
│   ├── data-filtering/         Standalone QC, filtering and sex-analysis plots
│   ├── spline/                 Spline DE fit, its interpretation, composition-adjusted check
│   ├── GSEA/                   GO enrichment by direction and per trajectory cluster
│   ├── cibersortx/             Deconvolution: input files, single-cell reference, plots
│   └── run_all.R               Runs the main R analysis in order
├── Results-presentation/
│   ├── Figures/                All figures (quality-control/ holds QC plots + QC_summary.md)
│   ├── Tables/                 Summary tables saved as images
│   └── analysis-output/        Fitted models, DE and enrichment tables, edgeR QC plots
└── environments/               Local R analysis environment (analysis.yml)
```

------------------------------------------------------------------------

## Setup {#setup}

Raw-data processing (steps 0–5) runs on the ETH **Euler** cluster. The R analysis runs locally in RStudio.

### Euler: preprocessing environment (Pixi)

All preprocessing tools are defined in `preprocessing/pixi.toml` and pinned in `pixi.lock`. Put `pixi` on your `PATH` (or set `PIXI_BIN`), then from the repository root:

``` sh
bash preprocessing/scripts/submit-install.sh
```

This installs the environment as a Slurm job. Every later job runs its tools through `preprocessing/pixi.sh`, which keeps caches, temporary files and the R library inside `preprocessing/.runtime/`, and refuses to start if the environment is missing or out of date.

### Local: R analysis environment

``` sh
conda env create -f environments/analysis.yml
```

Open the RStudio project (`*.Rproj` in the repository root) with R from this environment. The analysis scripts build all paths with `here()`, so they must be run from the project. Main packages: edgeR, DESeq2, splines, tidyverse, clusterProfiler, enrichplot, org.Hs.eg.db, fgsea, msigdbr, pheatmap.

------------------------------------------------------------------------

## Running the pipeline {#running-the-pipeline}

### 1–5. Preprocessing (Euler)

All commands run from anywhere; the scripts find the repository root themselves.

``` sh
bash preprocessing/scripts/raw/download-fastq.sh                 # FASTQs + ENA metadata, MD5-checked
bash preprocessing/scripts/qc/submit-fastqc.sh                   # FastQC, one Slurm task per FASTQ
bash preprocessing/scripts/qc/submit-multiqc.sh                  # MultiQC report
bash preprocessing/scripts/reference/download-genome.sh          # hg38 FASTA (UCSC)
bash preprocessing/scripts/reference/download-gtf.sh             # GENCODE v50 basic
bash preprocessing/scripts/reference/submit-build-index.sh       # STAR index
bash preprocessing/scripts/alignment/submit-align-fastq.sh       # STAR, one Slurm task per sample
bash preprocessing/scripts/alignment/quick-check-bams.sh         # samtools quickcheck
bash preprocessing/scripts/counting/submit-feature-counting.sh   # featureCounts
```

To extract versioned gene IDs and chromosome names from the reference GTF:

```sh
python3 preprocessing/scripts/reference/gene-chromosomes.py
```

This writes `index/gene_chromosomes.tsv`.

`download-fastq.sh` throttles parallel downloads, resumes partial files and verifies each file against its ENA MD5 checksum, so it can be re-run safely. Optionally, `preprocessing/scripts/alignment/submit-package-outputs.sh` archives the mapping folder as a zstd-compressed tarball.

### 6–15. Main R analysis (local)

From the project root:

``` sh
Rscript analysis/run_all.R
```

or `source("analysis/run_all.R")` in RStudio. Each script runs in a clean R session, and the run stops at the first script that fails. Set `run_from` at the top of `run_all.R` to skip steps that are up to date.

| Order | Script | Needs | Produces |
|----|----|----|----|
| 1 | `analysis/exploratory/01_samples.R` | `raw/samples.tsv`, `raw/ena/read_run.tsv` | `sample_metadata.tsv`, `sample_summary.tsv`, `sample_overview.png` |
| 2 | `analysis/exploratory/02_multi_vs_unique.R` | featureCounts summaries | `read_fate_unique.png`, `qc_featureCounts.png` |
| 3 | `analysis/data-pre-processing/Data-pre-processing.R` | unique count matrix, annotation, metadata | `protein_coding_counts.csv`, `plotting_counts.csv`, `gene_annotation.tsv`, `preprocessing_gene_numbers.tsv` |
| 4 | `analysis/exploratory/03_PCA.R` | `plotting_counts.csv` | `pca_age_groups.png` |
| 5 | `analysis/exploratory/04_sex_check.R` | full annotated count table (XIST is non-coding) | XIST vs RPS4Y1 plot |
| 6 | `analysis/exploratory/05_heatmap.R` | `plotting_counts.csv` | `heatmap_top50_variable_genes.png` |
| 7 | `analysis/spline/DE_spline.R` | `protein_coding_counts.csv`, metadata | `spline_fit.rds`, `spline_DE_all_genes.csv`, `spline_DE_sex_genes.csv`, `qc_plots.pdf` |
| 8 | `analysis/spline/DE_spline_interpretation.R` | `spline_fit.rds` | `spline_DE_clusters.csv`, elbow, cluster preview, trajectory clusters, `spline_top_genes.png` |
| 9 | `analysis/GSEA/2_cluster_gsea.R` | `spline_fit.rds` | `first_vs_last_ora.*`, `trajectory_inc_vs_dec_ora.*` |
| 10 | `analysis/GSEA/6_gene_set_analysis.R` | `spline_fit.rds`, `spline_DE_clusters.csv` | `fora_hallmark_results.csv`, `fora_gobp_results.csv`, four `fora_*.png` figures |

`DE_spline.R` is the only slow step. It saves everything later scripts need in `spline_fit.rds`, so clustering and enrichment can be changed and re-run without refitting.

### Data-filtering and sex-analysis plots (standalone)

The plotting scripts in `analysis/data-filtering/` share
`plot_preprocess.R`. It loads the current annotated unique featureCounts and
sample metadata, provides sample/gene summaries and raw count matrices, and
constructs expression views using `filterByExpr` followed by TMM on filtered
library sizes. PCA and sample correlations use TMM log2-CPM with
`prior.count = 2`; edgeR spline models use filtered raw counts and TMM
offsets. The age-only spline design is the default; sex-adjusted models and
male-only Y PCA use their own designs and can retain different genes.
Run `Rscript analysis/data-filtering/plot_preprocess.R` to inspect sample
summaries and the age-filtered gene count.

These plotting scripts use the current featureCounts files, which may differ
from saved `analysis/data/` matrices and `spline_fit.rds`. Rerun the main
analysis pipeline separately to update those results. The exploratory PCA and
heatmap outside `analysis/data-filtering/` still use their original
low-count filter and DESeq2 VST.

The standalone `analysis/data-filtering/plot_read_filtering.R` script generates
fourteen QC and filtering plots in `Results-presentation/Figures/data-filtering/`.
Run it from the project root with `Rscript analysis/data-filtering/plot_read_filtering.R`.
It needs the sample sheet, FastQC MultiQC summary and HTML report, STAR final
logs, both featureCounts summaries, the annotated unique-count matrix, the
analysis metadata, chromosome annotations, and edgeR.
Sample bars have small gaps; only the total-read plot also includes empty
weeks. The quality-score plot sums reads across samples by Phred score, reports
the percentage with mean Phred score at least 29 and the lowest sample-average
score, and shows background bands below 20, 20–28, and
28 and above. The
multimapper plot shows raw alignment-record counts from the multi-mapping
category in unique-read mode, with the percentage assigned in the multimapper
run labelled above each bar; these records are not distinct reads. Plot 08 sums
unfiltered protein-coding gene-assigned read counts per sample. Plot 09 bins
each protein-coding gene's total count across samples in 100,000-read bins,
including genes with zero counts; its gene-count axis uses a log1p scale.
Plot 10 counts protein-coding genes that pass edgeR `filterByExpr` with the
spline analysis design and have at least one uniquely assigned read in the
sample being plotted. The filter is applied across samples, not separately to
each sample.

To compare unique-mode featureCounts assignments before and after the reference
haplotype/PAR fix, run
`Rscript analysis/data-filtering/plot_haplo_fix.R`. It compares the archived
pre-fix summary in `quantification/Output/featurecounts-06112026/` with the
current summary and writes
`Results-presentation/Figures/data-filtering/24_haplo_fix_unique_assignment.png`.
Run `Rscript analysis/data-filtering/table_haplo_fix_genes.R` to generate the
top five increases and decreases in unique gene counts as PNG and TSV files in
`Results-presentation/Tables/data-filtering/`.
Plots 11–13 use TMM log2-CPM for the 500 most variable age-filtered
protein-coding genes. Plot 11 shows PC1 against PC2, coloured by sex (pink for female, blue
for male) with darker points indicating greater total FastQC read depth; plots
12 and 13 show the corresponding sample scores against WPC. Plot 12 uses the
same sex colours as plot 11 without a legend.
The standalone `analysis/data-filtering/plot_sex_analysis.R` script generates
plots 14–20 in the same folder. Run it from the project root with
`Rscript analysis/data-filtering/plot_sex_analysis.R`. It uses the sample sheet,
analysis metadata, FastQC summary, annotated unique-count matrix,
`index/gene_chromosomes.tsv`, and edgeR. Plots 14 and 15 show PC1 and PC2
against WPC, and plot 16 shows PC1 against PC2, for age-filtered protein-coding
X- and Y-chromosome genes using the shared TMM log2-CPM view;
points use the same sex and read-depth colouring as plot 11. Plot 17 compares
samples by sex using the raw sum of uniquely assigned reads across all
protein-coding Y-chromosome genes, without read-depth normalization.
Plots 18–20 show PC1 vs PC2 and each component vs WPC for male samples only.
Their filter and TMM factors are estimated on the male protein-coding counts
before selecting Y-chromosome genes.

Run `Rscript analysis/data-filtering/plot_heatmap.R` for plot 26: the 50 most
variable genes from the shared age-filtered TMM log2-CPM view, scaled by gene
and displayed with samples ordered by age.

### 16–18. Deconvolution with CIBERSORTx

Not part of `run_all.R`, because one step runs on the CIBERSORTx website.

1. **Mixture file (local R):** `analysis/cibersortx/make_cibersortx_mixture.R` converts the unfiltered protein-coding counts to TPM (linear scale, gene symbols) → `cibersortx_mixture_TPM.txt`.
2. **Single-cell reference (Google Colab or Euler):** `analysis/cibersortx/make_signature_reference.py` samples up to 200 cells per cell class from the forebrain and midbrain cells of the Braun *et al.* (2023) atlas (`human_dev.h5ad`, too large for a laptop) and writes `cibersortx_sc_reference.txt`. The Colab notebook used is in `analysis/cibersortx/cibersort_data_prep.py`.
3. **CIBERSORTx (cibersortx.stanford.edu):** Create Signature Matrix (scRNA-Seq input, default settings); then Impute Cell Fractions with S-mode batch correction, quantile normalisation disabled, relative mode, 100 permutations.
4. **Plots (local R):** save the results table as `analysis/data/Cibersort/cibersort_results_plotting.txt` and run `analysis/cibersortx/plot_cibersortx_results.R`.

### Composition-adjusted model (documented, not pursued)

`analysis/spline/DE_spline_composition.R` refits the spline model with the progenitor (radial glia + neuronal IPC) and neuronal (neuroblast + neuron) fractions as covariates, and `DE_spline_composition_interpretation.R` clusters and annotates the result. The fractions turned out to be nearly collinear with age (see Methods), so these results are not interpreted; the scripts are kept to document the check.

------------------------------------------------------------------------

## Methods summary {#methods-summary}

**Read QC.** FastQC (v0.13.0) and MultiQC. Quality was good across all samples, so no trimming was applied. Two samples were examined in more detail and kept: ERR2598151 (lowest depth, highest duplication) and ERR2598121 (lowest assignment rate, mostly multimapping reads). Details in `Results-presentation/Figures/quality-control/QC_summary.md`.

**Reference and alignment.** hg38 (UCSC) restricted to the chromosomes used by GENCODE, with the chrY pseudoautosomal regions masked so PAR reads count once (on chrX). STAR 2.7.11b index built with the GENCODE v50 basic annotation (`--sjdbOverhang 99`, read length − 1). Reads aligned with STAR (default multimapping settings), coordinate-sorted BAM output, indexed with samtools.

**Counting.** `Rsubread::featureCounts` with GENCODE v50 basic: exons summarised to genes, reverse-stranded (`strandSpecific = 2`). Counted once with uniquely mapped reads only and once including multimappers; the unique-read matrix is used for all analyses. Reads overlapping more than one gene are not counted (featureCounts default).

**Gene sets** (`Data-pre-processing.R`). Protein-coding genes only, as in Cardoso-Moreira *et al.* Two matrices: `protein_coding_counts.csv` (20,107 genes, no expression filter) for edgeR and deconvolution, where edgeR applies its own filter; and `plotting_counts.csv` (15,902 genes with ≥ 10 reads in ≥ 3 samples) for PCA and the heatmap. The sex check uses the full table because XIST is non-coding.

**Exploration.** PCA on DESeq2 variance-stabilised counts of the 500 most variable genes; heatmap of the 50 most variable genes (TMM log2 CPM).

**Spline differential expression** (`DE_spline.R`, edgeR):

- `filterByExpr` on the unfiltered protein-coding counts, then TMM normalisation.
- Design: intercept + natural cubic spline of age, `ns(wpc, df = 3)` (interior knots at the 33rd and 67th percentiles of age), + sex (female reference).
- `estimateDisp(robust = TRUE)`, `glmQLFit(robust = TRUE)`.
- Joint quasi-likelihood F-test on the three spline coefficients (null: flat trajectory), Benjamini–Hochberg FDR.
- Goodness of fit: R² of fitted vs observed log2 CPM (prior count 2) per gene. Age-varying = FDR < 0.05 **and** R² ≥ 0.3, following the R² cutoff of Cardoso-Moreira *et al.*

**Trajectory clustering** (`DE_spline_interpretation.R`). Each age-varying gene's fitted curve is predicted at 100 ages from 4 to 20 wpc (same spline knots as the fit; sex at reference), z-scored per gene so only shape matters, and clustered with k-means (k = 6, chosen from the elbow plot and cluster previews; 50 random starts, seed 1). Clusters are numbered by the age at which they peak.

**Enrichment.** `2_cluster_gsea.R`: age-varying genes split into increasing / decreasing (fitted endpoints, and Spearman ρ of the fitted curve with age ≥ 0.8 / ≤ −0.8), tested for GO Biological Process over-representation with `clusterProfiler::enrichGO`. `6_gene_set_analysis.R`: each trajectory cluster tested against MSigDB Hallmark and GO:BP gene sets with `fgsea::fora`. Both use hypergeometric tests with BH correction and every gene tested in the DE model as background.

**Deconvolution.** CIBERSORTx with a signature matrix built from the first-trimester human brain atlas of Braun *et al.* (2023; forebrain and midbrain cells, up to 200 per `CellClass`), S-mode batch correction, quantile normalisation disabled, relative mode, 100 permutations. Mixture: TPM of the unfiltered protein-coding genes. The atlas covers 5–14 post-conception weeks, so fractions for the 16–20 wpc samples are less certain.

**Composition vs age.** The CIBERSORTx neural fractions were added as covariates to the spline model. They were nearly collinear with age:

| Covariate | Mean fraction | Spearman ρ with wpc | Variance explained by age |
|----|----|----|----|
| Progenitor (radial glia + neuronal IPC) | 0.30 | −0.93 | 0.91 |
| Neuronal (neuroblast + neuron) | 0.34 | 0.80 | 0.69 |

The model therefore cannot reliably separate an age effect from a composition effect, and the adjusted results were not interpreted. Separating the two would need cell-type-resolved data.

------------------------------------------------------------------------

## Outputs {#outputs}

### Figures (`Results-presentation/Figures/`)

| File | Shows |
|----|----|
| `sample_overview.png` | Every sample by age and sequencing depth, coloured by sex |
| `quality-control/` | Read quality (FastQC) and read assignment (featureCounts) per sample |
| `pca_age_groups.png` | PCA of samples coloured by age, with age-group means |
| `heatmap_top50_variable_genes.png` | The 50 most variable protein-coding genes, samples ordered by age |
| `spline_elbow.png`, `spline_cluster_preview.png` | Choosing the number of trajectory clusters |
| `spline_trajectory_clusters.png` | Scaled trajectories of all age-varying genes per cluster |
| `spline_top_genes.png` | 3 genes with the largest increase and 3 with the largest decrease (|ρ| ≥ 0.8), observed expression with fitted curve |
| `first_vs_last_ora.png`, `trajectory_inc_vs_dec_ora.png` | GO enrichment of decreasing vs increasing genes |
| `fora_*.png` | Hallmark and GO:BP enrichment per trajectory cluster |
| `cibersortx_fractions_vs_wpc.png`, `cibersortx_fractions_bars.png` | Estimated cell-type fractions per sample and against age |
| `cibersortx_fit_vs_wpc.png` | CIBERSORTx goodness of fit per sample against age |

### Tables (`Results-presentation/analysis-output/`, `Tables/`, `analysis/data/`)

| File | Contents |
|----|----|
| `spline_fit.rds` | Fitted edgeR model, design, spline basis, metadata and test results (input for later scripts) |
| `spline_DE_all_genes.csv` | Age test for every tested gene (logCPM, F, p-value, FDR, R²) |
| `spline_DE_sex_genes.csv` | Sex effect (male vs female, adjusted for age) for every tested gene |
| `spline_DE_clusters.csv` | Age-varying genes with their trajectory cluster |
| `first_vs_last_ora.csv`, `trajectory_inc_vs_dec_ora.csv`, `fora_*_results.csv` | Full enrichment results, including the genes behind each term |
| `qc_plots.pdf` | edgeR checks: MDS coloured by age, BCV, QL dispersion |
| `analysis/data/preprocessing_gene_numbers.tsv` | Genes remaining after each filtering step |
| `analysis/data/Cibersort/` | CIBERSORTx mixture, single-cell reference and results |

------------------------------------------------------------------------

## Known issues {#known-issues}

- `analysis/GSEA/6_gene_set_analysis.R`: the GO:BP dot plot and bar chart take the top 5 terms per cluster without an FDR filter, although their subtitles say "FDR < 0.05"; its "gene ratio" is overlap / pathway size, unlike clusterProfiler's GeneRatio.
- `environments/environment.align.yml` and its lock file are from the earlier micromamba setup; preprocessing now uses Pixi (`preprocessing/pixi.toml`).
- `analysis/DEU/` is empty: differential exon usage was considered but not done (it has the same composition confound as gene-level expression).

------------------------------------------------------------------------

## References {#references}

- Cardoso-Moreira M, *et al.* Gene expression across mammalian organ development. *Nature* 571, 505–509 (2019). <https://doi.org/10.1038/s41586-019-1338-5>
- Braun E, *et al.* Comprehensive cell atlas of the first-trimester developing human brain. *Science* 382, eadf1226 (2023). <https://doi.org/10.1126/science.adf1226>
- Newman AM, *et al.* Determining cell type abundance and expression from bulk tissues with digital cytometry. *Nature Biotechnology* 37, 773–782 (2019).

# 16S microbiome pipeline: from FASTQ to figures

A complete and reusable workflow for 16S rRNA gene (amplicon) data. It starts with raw FASTQ files and ends with statistics, publication figures and Excel tables. It was developed for livestock gut microbiota (pigs, poultry, *in vitro* fermentation), but it works for any 16S study.

- **Two routes from FASTQ to ASVs:** QIIME 2 (Linux / WSL) or DADA2 in R (also Windows), for Illumina and PacBio full-length reads
- **One R analysis** for both routes, controlled by one settings file: you do not edit the code
- **An example with a known answer:** simulated reads, so you can test your installation and see what the pipeline finds and misses

```mermaid
flowchart LR
  A[FASTQ files] --> B[QIIME 2<br/>01_qiime2]
  A --> C[DADA2 in R<br/>02_dada2_R<br/>Illumina or PacBio]
  B --> D[ASV table, taxonomy,<br/>tree, sequences]
  C --> D
  D --> E[PICRUSt2<br/>03_picrust2]
  D --> F[Statistics and figures in R<br/>04_analysis]
  E --> F
  M[Metadata, pH, VFA ...] --> F
```

## What you get

All figures below come from the example data in this repository.

| Alpha diversity | Beta diversity (4 distances, PERMANOVA, PERMDISP) |
|---|---|
| ![Alpha diversity](docs/figures/1_Alpha_diversity.png) | ![Beta diversity](docs/figures/2_Beta_all_distances.png) |
| **Taxonomic composition** | **LEfSe** |
| ![Genera](docs/figures/3_Taxonomy_Genus_per_sample.png) | ![LEfSe](docs/figures/5a_LEfSe.png) |
| **ANCOM-BC2** | **MaAsLin2** |
| ![ANCOM-BC2](docs/figures/5b_ANCOMBC2.png) | ![MaAsLin2](docs/figures/5c_MaAsLin2.png) |
| **Which methods agree?** | **Predicted functions (PICRUSt2)** |
| ![Overview](docs/figures/5d_Differential_overview.png) | ![Pathway heatmap](docs/figures/6b_Function_heatmap.png) |
| **Genera and measured parameters** | **Parameters on the ordination** |
| ![Correlations](docs/figures/7a_Correlation_parameters.png) | ![envfit](docs/figures/7b_PCoA_parameters.png) |

Every step also writes an Excel file with the values, the tests and the adjusted P values. The full list of steps:

| Step | Method |
|---|---|
| Cleaning | Removes chloroplast and mitochondria, reagent contaminants (decontam, with negative controls) and samples with few reads |
| Rarefaction | Rarefaction curve of each sample |
| Alpha diversity | Observed, Chao1, Shannon, Simpson, Pielou, Faith's PD; Kruskal-Wallis + Dunn (BH), ANOVA with block |
| Beta diversity | Bray-Curtis, Jaccard, unweighted and weighted UniFrac; PCoA, PERMANOVA, PERMDISP, pairwise PERMANOVA (BH) |
| Taxonomy | Phylum and genus bar plots per sample and per group; tests for all taxa |
| Core microbiome | Prevalence of each genus in each group |
| Differential abundance | LEfSe, ANCOM-BC2, MaAsLin2, and an overview of which methods agree |
| Function | PICRUSt2 MetaCyc pathways: PCA, heatmap, tests |
| Correlations | Spearman: genera with parameters, pathways and other genera; envfit |

## Does it find the right answer?

The example is simulated, so the true answer is known. The pipeline (QIIME 2 route) was compared with it:

<img src="docs/figures/8_Found_vs_true.png" width="420" alt="Found against true genus abundance">

Nine genera really change between the treatments:

| Method | Real changes found | False positives |
|---|---|---|
| LEfSe | 7 of 9 | 2 (*Lactobacillus*, *Oscillospira*) |
| ANCOM-BC2 | 7 of 9 | 0 |
| MaAsLin2 | 8 of 9 | 1 (*Lactobacillus*) |
| Found by at least 2 methods | 8 of 9 | 1 (*Lactobacillus*) |

The two contaminants that were added to the reads (*Ralstonia* and *Bradyrhizobium*) were both found and removed. This is one easy, simulated data set: it shows that the pipeline works, not how well each method performs in general.

## Quick start with the example

Linux, macOS, or Windows with [WSL](https://learn.microsoft.com/windows/wsl/install), with [conda](https://docs.conda.io) installed.

```bash
git clone https://github.com/zeeshanakram219/microbiome-16S-pipeline.git
cd microbiome-16S-pipeline

# 1. FASTQ -> ASVs, taxonomy, tree (about 10 minutes)
conda env create -n qiime2-amplicon-2024.10 --file https://data.qiime2.org/distro/amplicon/qiime2-amplicon-2024.10-py310-linux-conda.yml
conda activate qiime2-amplicon-2024.10
bash 01_qiime2/run_qiime2.sh config/qiime2_example.sh

# 2. Predicted functions (optional; needs well above 8 GB of memory)
conda env create -f envs/picrust2.yml
conda activate picrust2
bash 03_picrust2/run_picrust2.sh results/example/qiime2/export results/example/picrust2

# 3. Statistics and figures (a few minutes)
conda env create -f envs/r_16s.yml
conda activate r_16s
Rscript 04_analysis/run_analysis.R config/analysis_example.R
Rscript example/check_against_truth.R
```

The results are in `results/example/analysis`. No PICRUSt2? Put `pathways = NULL` in `config/analysis_example.R`.

**Only R, for example RStudio on Windows?** Run `envs/install_R_packages.R`, open `microbiome-16S-pipeline.Rproj`, and then:

```r
config_file <- "config/dada2_example.R"
source("02_dada2_R/dada2_illumina.R")      # FASTQ -> ASVs, in place of QIIME 2

config_file <- "config/analysis_example.R" # first change the input paths to results/example/dada2/
source("04_analysis/run_analysis.R")
```

## Use it for your own study

1. Put your FASTQ files and `metadata.tsv` in `data/`. Git ignores this folder, so your data are not uploaded.
2. Copy a settings file from `config/` and change it. [`config/analysis_template.R`](config/analysis_template.R) explains every option.
3. Run the same commands with your settings file.

The step-by-step instructions, including how to choose the DADA2 truncation lengths and how to read the results, are in **[docs/GUIDE.md](docs/GUIDE.md)**. A text for your Materials and Methods, with references, is in **[docs/METHODS_TEXT.md](docs/METHODS_TEXT.md)**.

## Folders

```
01_qiime2/     FASTQ -> ASVs with QIIME 2, manifest maker
02_dada2_R/    FASTQ -> ASVs with DADA2 in R: Illumina paired-end and PacBio HiFi
03_picrust2/   predicted functions
04_analysis/   run_analysis.R and one file per part of the analysis (R/)
config/        settings files: examples and templates
example/       example FASTQ files, metadata and the true answer
envs/          software versions
databases/     where to get SILVA
docs/          guide, methods text, figures
```

## Tested with

The example was run from FASTQ to figures with QIIME 2 2024.10, PICRUSt2 2.6.3, R 4.3, dada2 1.30, phyloseq 1.46, vegan 2.7, ANCOMBC 2.4, Maaslin2 1.16, microbiomeMarker 1.8 and decontam 1.22 on Linux. Newer QIIME 2 releases are listed in the [QIIME 2 library](https://library.qiime2.org); they were not tested here. `microbiomeMarker` was removed from Bioconductor in release 3.21, so for R versions newer than 4.4 it is installed from GitHub.

## Citation and licence

If this pipeline helps your work, please cite this repository (button *Cite this repository* on GitHub) **and the tools that it runs** ([list](docs/METHODS_TEXT.md#references)).

The code has the [MIT licence](LICENSE). The example sequences come from Greengenes 13_8 and have the CC BY-SA 3.0 licence ([details](example/README.md)).

## Author and acknowledgements

**Muhammad Zeeshan Akram**, postdoctoral researcher, animal gut health and microbiota, KU Leuven, Belgium.
Questions or problems: please open an [issue](https://github.com/zeeshanakram219/microbiome-16S-pipeline/issues).

The PacBio script is based on the DADA2 tutorial written by Luke Comer (KU Leuven, PhD) and on the DADA2 long-read workflow of Callahan et al. (2019).

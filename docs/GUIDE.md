# Guide: analyse your own 16S data

- [1. Before you start](#1-before-you-start)
- [2. FASTQ to ASVs](#2-fastq-to-asvs): [QIIME 2](#route-a-qiime-2), [DADA2 Illumina](#route-b-dada2-in-r-illumina), [DADA2 PacBio](#route-c-dada2-in-r-pacbio-full-length-16s)
- [3. Predicted functions](#3-predicted-functions-picrust2)
- [4. Statistics and figures](#4-statistics-and-figures)
- [5. How to read the results](#5-how-to-read-the-results)
- [6. Problems and solutions](#6-problems-and-solutions)

## 1. Before you start

**Metadata.** A tab-separated file (`metadata.tsv`), one row per sample. The first column is the sample ID, with the same names as the FASTQ files. Add your treatment, your block (run, pen, batch) and your measurements (pH, VFA, ...). Leave missing values empty. Look at [`example/metadata.tsv`](../example/metadata.tsv).

**Ask your sequencing company:** Which region and primers? Are the primers already removed? Are the reads paired (R1 + R2) or already merged into one file per sample?

**Negative controls.** Sequence at least a few extraction blanks (3 or more). They let you find contaminants, which matter most in samples with little bacterial DNA.

**Working folder.** Run all commands from the main folder of the repository.

## 2. FASTQ to ASVs

Use **one** route for a study. Routes A and B gave nearly the same result for the example, but do not mix them in one analysis.

### Route A: QIIME 2

```bash
bash 01_qiime2/make_manifest.sh data/fastq paired > data/manifest.tsv   # or: single
cp config/qiime2_example.sh config/my_study.sh                          # then change the values
bash 01_qiime2/run_qiime2.sh config/my_study.sh
```

On Windows, use WSL. Your `C:` drive is at `/mnt/c/` there.

**Choose the truncation lengths.** The script skips the steps that already have output, so you can do this:

1. Run the script until step 2 is finished, then stop it (Ctrl + C).
2. Open `demux.qzv` (or `demux-trimmed.qzv`) at <https://view.qiime2.org>. Look at the quality plot.
3. Cut the reads where the quality drops (median below about 25). R2 is usually worse than R1.
4. Check the overlap. `TRUNC_F + TRUNC_R` must be at least the length of the region + 12 bp. V3-V4 without primers is about 400-430 bp, so the sum must be 442 or more.
5. Put the values in your config and start the script again.

If you already ran DADA2 and want other values, first delete `dada2`, `table.qza`, `rep-seqs.qza`, `taxonomy.qza`, the tree files, `export` and `core-metrics` (or use a new `OUT` folder).

**Reads already merged by the company?** Set `LAYOUT=single`. DADA2 is made for raw reads, because it learns the error rates from the quality scores. It also runs with merged reads, but ask for the raw R1 and R2 files if you can.

### Route B: DADA2 in R, Illumina

Copy `config/dada2_example.R`, change it, and run `Rscript 02_dada2_R/dada2_illumina.R config/my_dada2.R`.

- `trunc_len` is counted **before** the primers are removed: `trunc_len` 247 with a 17 bp primer keeps 230 bp.
- The primers are removed by length, so all reads must start with the primer. If they do not, use cutadapt (route A).
- Look at `quality_R1.png` and `quality_R2.png`, then change `trunc_len` and run again.

### Route C: DADA2 in R, PacBio full-length 16S

Copy `config/dada2_pacbio_template.R`, change it, and run `Rscript 02_dada2_R/dada2_pacbio.R config/my_pacbio.R`. The script finds the primers, turns all reads in the same direction and uses the PacBio error model. `read_lengths.png` must show one clear peak at about 1,450-1,500 bp.

### Check the read numbers

Open `read-tracking.tsv`. A large loss tells you where the problem is:

| Large loss at | Usual reason |
|---|---|
| Filtering | Truncation too long (bad quality at the ends), or reads shorter than the truncation length |
| Merging | Truncation too short: R1 and R2 do not overlap any more |
| Chimera removal (more than about 25 % of the reads) | Primers are still in the reads |

## 3. Predicted functions (PICRUSt2)

```bash
bash 03_picrust2/run_picrust2.sh results/my_study/qiime2/export results/my_study/picrust2 4
```

Add `EC,KO` at the end if you also want KEGG orthologs. Check `weighted_nsti.tsv`: it is the distance between your bacteria and the reference genomes. Values above about 1 mean that the prediction is not reliable for that sample.

## 4. Statistics and figures

Copy `config/analysis_template.R`, change it, and run `Rscript 04_analysis/run_analysis.R config/my_analysis.R`. Common designs:

| Your study | Settings |
|---|---|
| Treatments with a control | `group`, `group_levels` (control first) |
| Repeated in several runs, pens or batches | also `block = "run"`. PERMANOVA then permutes within the block, ANCOM-BC2 has the block as a covariate, and MaAsLin2 has it as a random effect |
| Two experiments in one table, e.g. *in vivo* and *in vitro* | `split_by = "experiment"` |
| A group to show but not to test, e.g. the inoculum | `show_only = "Inoculum"` |
| Fermentation or performance data | `parameters = c(pH = "pH", Butyrate = "Butyrate (mol%)")` |
| You only have a genus table with relative abundance | `genus_table = "genus.xlsx"`. The steps that need reads are skipped |
| You have old QIIME 2 files | give the `.qza` files directly |

### Output files

| File | Content |
|---|---|
| `0_*` | Reads left after each cleaning step, contaminants, rarefaction curves |
| `1_Alpha_diversity` | Values, Kruskal-Wallis, ANOVA with block, Dunn test |
| `2_Beta_*` | PCoA for each distance, PERMANOVA, PERMDISP, pairwise tests |
| `3_Taxonomy_*` | Bar plots, mean and SD, tests for every phylum and genus |
| `4_Core_genera` | Prevalence of each genus in each group |
| `5a` - `5d` | LEfSe, ANCOM-BC2, MaAsLin2, overview |
| `6*_Function` | Predicted pathways |
| `7*` | Correlations and envfit |

## 5. How to read the results

**Beta diversity.** Read PERMANOVA and PERMDISP together. If PERMDISP is also significant, the groups differ in spread, and a part of the PERMANOVA result can come from that.

**Differential abundance.** The methods often disagree, because they make different assumptions:
- *LEfSe* uses raw P values without FDR correction, and it does not know about your block. It is good for exploring, but it gives false positives.
- *ANCOM-BC2* corrects for compositional data and tests how sensitive the result is to zeros. It is the most careful one here.
- *MaAsLin2* uses a linear model with the block as a random effect.

Trust a genus more when two or three methods find it (`5d_Differential_overview`). Decide which method is your main one **before** you see the results, and report it.

**Relative abundance.** When one genus goes up, the others go down in %, also if their real number did not change. Use qPCR or flow cytometry if you need absolute numbers.

**Correlations.** The Excel file has two versions. `rho` and `q` use all samples: if a treatment increases both a genus and butyrate, they correlate, even without a direct link. `rho_within` and `q_within` first remove the treatment and block means, and show the link inside the groups. Be careful with a correlation that exists only in the first version. The heatmaps show the first version.

**Predicted functions.** PICRUSt2 predicts what the bacteria *could* do, from their 16S gene. It does not measure activity. A correlation between a genus and a predicted pathway is partly automatic, because both come from the same reads.

**Small groups.** With fewer than about 5 samples per group, a result that is not significant does not show that there is no effect.

## 6. Problems and solutions

| Message or problem | Solution |
|---|---|
| `$'\r': command not found` | The script has Windows line endings. Use `git clone`, not copy and paste, or run `sed -i 's/\r$//' file.sh` |
| "scikit-learn version" error in `classify-sklearn` | The classifier was made for another QIIME 2 release. Download the right one |
| Almost everything is "Unassigned" | Reads in the wrong direction, or a classifier for another region |
| `No sample ID is the same in the table and in the metadata` | Compare the names: spaces, `-` and `_`, capitals |
| `Groups not in group_levels, left out` | Check the spelling in `group_levels`; or it is what you want |
| PICRUSt2 stops with "Killed" | Not enough memory. Use a server |
| A step wrote `<step>_ERROR.txt` | Read the message; the other steps are finished |
| `boundary (singular) fit` in MaAsLin2 | The block explains almost no variation for that genus. The result can be used |

# Example data

Simulated 16S V3-V4 reads (2 x 250 bp, primers 341F/806R): 4 treatments x 3 runs x 2 replicates = 24 samples, and 3 negative controls. **The samples, treatments and fermentation values are invented.** They do not come from a real experiment. The template sequences are real 16S genes.

Because the data are simulated, the right answer is known:

| File | Content |
|---|---|
| `fastq/`, `manifest.tsv`, `metadata.tsv` | Input for the pipeline |
| `truth_genus_relabund.tsv` | True genus abundance (%) of each sample |
| `truth_effects.tsv` | True log2 fold change, High vs Control. Low and Medium have 1/3 and 2/3 of this effect |
| `check_against_truth.R` | Compares the results with the truth |
| `simulate_example.py` | The script that made the data. It can also make PacBio HiFi reads (`--pacbio`) |
| `reference/` | Small reference set for the demo only |

The data also contain things that go wrong in real studies: sequencing errors, PCR chimeras, chloroplast reads, reagent contaminants (*Ralstonia*, *Bradyrhizobium*) and a run (block) effect.

It is an easy data set: about 3,400 reads per sample, a small community, and the source sequences are in the demo reference. Real samples are harder.

**Licence.** The sequences and taxonomy in `reference/` and the reads in `fastq/` come from Greengenes 13_8 (McDonald et al. 2012, doi:10.1038/ismej.2011.139), licence [CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/). The MIT licence of this repository is for the code only.

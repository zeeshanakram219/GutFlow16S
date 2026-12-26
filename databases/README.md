# Reference databases

The reference in `example/reference` is a small demo set. **Do not use it for a real study.** Download one of these and put it in this folder (it is ignored by git).

| Route | File | Where |
|---|---|---|
| QIIME 2 | SILVA 138 naive Bayes classifier (`.qza`) | <https://library.qiime2.org/data-resources> |
| DADA2, Illumina | `silva_nr99_v138.2_toGenus_trainset.fa.gz` | <https://zenodo.org/records/14169026> |
| DADA2, PacBio | `silva_nr99_v138.2_toSpecies_trainset.fa.gz` | <https://zenodo.org/records/14169026> |

- A QIIME 2 classifier only works with the scikit-learn version it was trained with. Choose the one made for your QIIME 2 release.
- You can also train a classifier for your own primers: leave `CLASSIFIER=""` in the config and give `REF_SEQS` (FASTA) and `REF_TAX` (ID, tab, taxonomy).
- Use the same database for all the studies that you want to compare, and report its version.

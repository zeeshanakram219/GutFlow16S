# Text for Materials and Methods

Change the parts in **[brackets]**, delete what you did not use, and check that the versions are the ones that you ran (`sessionInfo.txt`, `qiime info`).

## FASTQ to ASVs, QIIME 2

> Raw paired-end reads of the **[V3-V4]** region of the 16S rRNA gene were processed in QIIME 2 **[2024.10]** (Bolyen et al., 2019). Primers were removed with cutadapt (Martin, 2011). Reads were truncated at **[230]** (forward) and **[220]** bp (reverse), and amplicon sequence variants (ASVs) were inferred with DADA2, including merging and chimera removal (Callahan et al., 2016). Taxonomy was assigned with a naive Bayes classifier (Bokulich et al., 2018) trained on **[SILVA 138]** (Quast et al., 2013). Chloroplast and mitochondrial sequences were removed. A phylogenetic tree was built with MAFFT (Katoh and Standley, 2013) and FastTree 2 (Price et al., 2010).

## FASTQ to ASVs, DADA2 in R

> Raw reads were processed with the R package dada2 **[1.30]** (Callahan et al., 2016) **[, with the error model for PacBio reads (Callahan et al., 2019)]**. Reads with more than **[2]** expected errors were removed. Chimeras were removed with the consensus method. Taxonomy was assigned with the naive Bayesian classifier of dada2 and **[SILVA 138.2]** (Quast et al., 2013), with a minimum bootstrap confidence of **[50]**. ASVs were aligned with DECIPHER (Wright, 2015), and a neighbour-joining tree, rooted at the midpoint, was built with phangorn (Schliep, 2011).

## Statistics

> Data were analysed in R **[4.3]** with phyloseq (McMurdie and Holmes, 2013) and vegan (Oksanen et al.). **[Contaminant ASVs were identified with the prevalence method of decontam (threshold 0.5) using negative controls (Davis et al., 2018).]** For diversity analyses, samples were rarefied to **[n]** reads. Alpha diversity was compared with the Kruskal-Wallis test, followed by Dunn's test. Beta diversity was based on Bray-Curtis, Jaccard, and unweighted and weighted UniFrac distances, visualised with principal coordinates analysis, and tested with PERMANOVA (9,999 permutations**[, restricted within run]**). Homogeneity of dispersion was tested with PERMDISP. Differentially abundant genera were identified with LEfSe (Segata et al., 2011; LDA score > **[3]**) in microbiomeMarker (Cao et al., 2022), ANCOM-BC2 (Lin and Peddada, 2024) and MaAsLin2 (Mallick et al., 2021)**[, with run as a covariate in ANCOM-BC2 and as a random effect in MaAsLin2]**. MetaCyc pathways were predicted with PICRUSt2 **[2.6.3]** (Douglas et al., 2020; Wright and Langille, 2025) and compared with the Kruskal-Wallis test. Correlations were calculated with Spearman's method on centred log-ratio transformed abundances. Parameters were fitted on the ordination with envfit. P values were adjusted with the Benjamini-Hochberg method, and q < 0.05 was considered significant.

LEfSe itself uses P values without adjustment. Say this in your text if you report LEfSe results.

## References

- Bokulich NA et al. (2018) Microbiome 6:90. doi:10.1186/s40168-018-0470-z
- Bolyen E et al. (2019) Nat Biotechnol 37:852-857. doi:10.1038/s41587-019-0209-9
- Callahan BJ et al. (2016) DADA2. Nat Methods 13:581-583. doi:10.1038/nmeth.3869
- Callahan BJ et al. (2019) PacBio 16S with DADA2. Nucleic Acids Res 47:e103. doi:10.1093/nar/gkz569
- Cao Y et al. (2022) microbiomeMarker. Bioinformatics 38:4027-4029. doi:10.1093/bioinformatics/btac438
- Davis NM et al. (2018) decontam. Microbiome 6:226. doi:10.1186/s40168-018-0605-2
- Douglas GM et al. (2020) PICRUSt2. Nat Biotechnol 38:685-688. doi:10.1038/s41587-020-0548-6
- Katoh K, Standley DM (2013) MAFFT. Mol Biol Evol 30:772-780. doi:10.1093/molbev/mst010
- Lin H, Peddada SD (2024) ANCOM-BC2. Nat Methods 21:83-91. doi:10.1038/s41592-023-02092-7
- Mallick H et al. (2021) MaAsLin2. PLoS Comput Biol 17:e1009442. doi:10.1371/journal.pcbi.1009442
- Martin M (2011) cutadapt. EMBnet.journal 17:10-12. doi:10.14806/ej.17.1.200
- McMurdie PJ, Holmes S (2013) phyloseq. PLoS ONE 8:e61217. doi:10.1371/journal.pone.0061217
- Oksanen J et al. vegan: Community Ecology Package. https://CRAN.R-project.org/package=vegan
- Price MN et al. (2010) FastTree 2. PLoS ONE 5:e9490. doi:10.1371/journal.pone.0009490
- Quast C et al. (2013) SILVA. Nucleic Acids Res 41:D590-D596. doi:10.1093/nar/gks1219
- Schliep KP (2011) phangorn. Bioinformatics 27:592-593. doi:10.1093/bioinformatics/btq706
- Segata N et al. (2011) LEfSe. Genome Biol 12:R60. doi:10.1186/gb-2011-12-6-r60
- Wright ES (2015) DECIPHER. BMC Bioinformatics 16:322. doi:10.1186/s12859-015-0749-z
- Wright RJ, Langille MGI (2025) PICRUSt2-SC. Bioinformatics, btaf269. doi:10.1093/bioinformatics/btaf269

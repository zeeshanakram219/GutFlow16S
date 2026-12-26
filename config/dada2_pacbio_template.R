# Settings for 02_dada2_R/dada2_pacbio.R  -  full-length 16S, PacBio HiFi. Change the values for your study.
cfg <- list(
  fastq_dir    = "data/fastq",
  pattern      = ".hifi_reads.fastq.gz",   # end of the file names (the rest is the sample ID)
  out_dir      = "results/my_pacbio_study/dada2",
  primer_F     = "AGRGTTYGATYMTGGCTCAG",   # 27F
  primer_R     = "RGYTACCTTGTTACGACTT",    # 1492R
  min_len      = 1000, max_len = 1600, max_ee = 2,
  pool         = "pseudo",
  reference    = "databases/silva_nr99_v138.2_toSpecies_trainset.fa.gz",
  min_boot     = 50,
  threads      = 4
)

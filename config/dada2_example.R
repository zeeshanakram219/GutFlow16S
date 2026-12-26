# Settings for 02_dada2_R/dada2_illumina.R  -  EXAMPLE DATA
# Copy this file and change the values for your own study.
cfg <- list(
  fastq_dir    = "example/fastq",
  pattern_R1   = "_R1.fastq.gz",       # end of the forward file names (the rest is the sample ID)
  pattern_R2   = "_R2.fastq.gz",
  out_dir      = "results/example/dada2",
  # Primers are removed by length, so every read must START with the primer.
  # Use c(0, 0) if they were already removed. 341F = 17 bp, 806R = 20 bp.
  primer_len   = c(17, 20),
  trunc_len    = c(247, 240),          # total length kept, counted before primer removal
  max_ee       = c(2, 2),
  pool         = FALSE,                # TRUE or "pseudo" finds more rare ASVs, but is slower
  # Real studies: download SILVA (see databases/README.md), e.g. "databases/silva_nr99_v138.2_toGenus_trainset.fa.gz"
  reference    = "example/reference/example_ref_dada2.fa.gz",
  min_boot     = 50,                   # bootstrap confidence for taxonomy (50 or 80)
  threads      = 2                     # on Windows the filtering step always uses 1
)

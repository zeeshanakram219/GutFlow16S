# =====================================================================
#  Settings for 04_analysis/run_analysis.R  -  TEMPLATE FOR YOUR STUDY
#  1. Copy this file, for example to config/my_study.R
#  2. Change the values. Lines that you delete go back to the default.
#  3. Rscript 04_analysis/run_analysis.R config/my_study.R
# =====================================================================
cfg <- list(
  out_dir       = "results/my_study/analysis",

  ## ---- Input files. .qza files from QIIME 2 can be used directly. ----
  feature_table = "results/my_study/qiime2/export/feature-table.tsv",   # or table.qza
  taxonomy      = "results/my_study/qiime2/export/taxonomy.tsv",        # or taxonomy.qza
  tree          = "results/my_study/qiime2/export/tree.nwk",            # or rooted-tree.qza, or NULL (no UniFrac)
  pathways      = "results/my_study/picrust2/pathways.tsv",             # or NULL (no functional analysis)
  metadata      = "data/metadata.tsv",                                  # first column = sample ID

  ## Only a genus table with RELATIVE abundance (no reads)? Use this instead of feature_table,
  ## taxonomy and tree (.xlsx or .tsv; columns Kingdom ... Genus, then one column per sample).
  ## Steps that need reads (rarefaction, UniFrac, ANCOM-BC2) are then skipped.
  genus_table   = NULL,

  ## ---- Design ----
  group         = "treatment",                       # metadata column to compare
  group_levels  = c("Control", "T1", "T2", "T3"),    # order in the plots; the FIRST one is the reference
  group_colours = NULL,                              # e.g. c(Control = "#1f77b4", T1 = "#ff7f0e", ...)
  block         = NULL,                              # e.g. "run", "pen" or "batch"; NULL = no block
  split_by      = NULL,                              # e.g. "experiment": one full analysis for each value
  show_only     = NULL,                              # e.g. "Inoculum": groups shown in the taxonomy plots, not tested

  ## ---- Negative controls (decontam) ----
  control_col   = NULL, control_value = NULL,        # e.g. "sample_type", "negative"

  ## ---- Measured parameters for the correlations: metadata column = label in the plots ----
  parameters    = NULL,                              # e.g. c(pH = "pH", Butyrate = "Butyrate (mol%)")

  ## ---- Steps to run ----
  steps = c("rarefaction", "alpha", "beta", "taxonomy", "core", "lefse", "ancombc2", "maaslin2",
            "overview", "function", "correlations"),

  ## ---- Cut-offs ----
  min_reads     = 1000,     # samples with fewer reads are removed
  rarefy_depth  = NULL,     # NULL = the smallest sample that is left
  n_perm        = 9999,     # permutations (PERMANOVA, PERMDISP, envfit)
  alpha         = 0.05,     # P / q cut-off
  top_genera    = 20,       # taxonomy bar plots
  prevalence    = 0.10,     # genera tested by ANCOM-BC2 and MaAsLin2: present in >= 10 % of the samples
  lefse_lda     = 3,        # LEfSe LDA cut-off
  maaslin_coef  = 1,        # MaAsLin2: smallest |log2 fold change| (1 = two-fold)
  core_prev     = 0.80,     # core genus: present in >= 80 % of the samples of a group ...
  core_abund    = 0.1,      # ... with >= 0.1 % relative abundance
  func_cut      = 1,        # pathways above this mean % go in the heatmap (top 30 if fewer than 10 pass)
  corr_pathways = 20,       # number of pathways in the genus-pathway heatmap
  dpi           = 600
)

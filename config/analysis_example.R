# Settings for 04_analysis/run_analysis.R  -  EXAMPLE DATA
# For your own study: copy config/analysis_template.R, which explains every option.
cfg <- list(
  out_dir       = "results/example/analysis",
  feature_table = "results/example/qiime2/export/feature-table.tsv",
  taxonomy      = "results/example/qiime2/export/taxonomy.tsv",
  tree          = "results/example/qiime2/export/tree.nwk",
  pathways      = "results/example/picrust2/pathways.tsv",
  metadata      = "example/metadata.tsv",
  group         = "treatment",
  group_levels  = c("Control", "Low", "Medium", "High"),
  block         = "run",
  control_col   = "sample_type", control_value = "negative",
  parameters    = c(pH = "pH", Total_VFA = "Total VFA (mmol/l)", Acetate = "Acetate (mol%)",
                    Propionate = "Propionate (mol%)", Butyrate = "Butyrate (mol%)", Ammonia = "NH3-N (mg/100 ml)"),
  dpi           = 200
)

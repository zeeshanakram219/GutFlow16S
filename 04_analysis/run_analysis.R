## =====================================================================
##  16S microbiome analysis: from ASV table to figures and Excel tables
##
##  Terminal : Rscript 04_analysis/run_analysis.R config/analysis_example.R
##  RStudio  : open microbiome-16S-pipeline.Rproj, then
##               config_file <- "config/my_study.R"
##               source("04_analysis/run_analysis.R")
##
##  Every step writes numbered files to out_dir. If one step fails, its message goes to
##  <step>_ERROR.txt and the other steps still run.
## =====================================================================
a <- commandArgs(trailingOnly = TRUE)
config_file <- if (length(a)) a[1] else if (exists("config_file")) config_file else "config/analysis_example.R"

suppressPackageStartupMessages({
  library(phyloseq); library(tidyverse); library(vegan); library(ggpubr); library(rstatix)
  library(pheatmap); library(openxlsx); library(readxl); library(ggrepel); library(ape)
})
for (f in sort(list.files("04_analysis/R", full.names = TRUE, pattern = "[.]R$"))) source(f)

cfg <- read_config(config_file)
ps  <- import_data(cfg)
parts <- if (is.null(cfg$split_by)) list(all = sample_names(ps)) else
  split(sample_names(ps), as.character(get_variable(ps, cfg$split_by)))

results <- lapply(names(parts), function(nm) {
  x <- make_experiment(ps, cfg, parts[[nm]], if (is.null(cfg$split_by)) NULL else nm)
  for (s in cfg$steps) x <- run_step(s, x)
  x
})
names(results) <- names(parts)
capture.output(sessionInfo(), file = file.path(cfg$out_dir, "sessionInfo.txt"))
cat("\nFinished. Results are in", cfg$out_dir, "\n")

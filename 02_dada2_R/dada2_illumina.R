## =====================================================================
##  DADA2 in R: Illumina paired-end FASTQ -> ASV table, taxonomy, tree
##  Terminal : Rscript 02_dada2_R/dada2_illumina.R config/dada2_example.R
##  RStudio  : open the project, set config_file <- "config/my_study.R", source this file
## =====================================================================
suppressPackageStartupMessages({ library(dada2); library(ggplot2) })
source("02_dada2_R/dada2_functions.R")
cfg <- load_config("config/dada2_example.R")
filt <- file.path(cfg$out_dir, "filtered"); dir.create(filt, recursive = TRUE, showWarnings = FALSE)
win <- .Platform$OS.type == "windows"

## ---- 1. Files -----------------------------------------------------------
all_f <- sort(list.files(cfg$fastq_dir, full.names = TRUE))
fnF <- all_f[endsWith(all_f, cfg$pattern_R1)]
ids <- substr(basename(fnF), 1, nchar(basename(fnF)) - nchar(cfg$pattern_R1))
fnR <- file.path(cfg$fastq_dir, paste0(ids, cfg$pattern_R2))
stopifnot("No forward files found: check fastq_dir and pattern_R1" = length(fnF) > 0,
          "Some R2 files are missing" = all(file.exists(fnR)))

## ---- 2. Quality profiles: use them to choose trunc_len -------------------
show <- seq_len(min(4, length(ids)))
ggsave(file.path(cfg$out_dir, "quality_R1.png"), plotQualityProfile(fnF[show]), width = 8, height = 6, dpi = 150)
ggsave(file.path(cfg$out_dir, "quality_R2.png"), plotQualityProfile(fnR[show]), width = 8, height = 6, dpi = 150)

## ---- 3. Filter and trim (primers removed by length) ------------------------
flF <- setNames(file.path(filt, paste0(ids, "_F.fastq.gz")), ids)
flR <- setNames(file.path(filt, paste0(ids, "_R.fastq.gz")), ids)
trk <- filterAndTrim(fnF, flF, fnR, flR, trimLeft = cfg$primer_len, truncLen = cfg$trunc_len, maxN = 0,
                     maxEE = cfg$max_ee, truncQ = 2, rm.phix = TRUE, multithread = if (win) FALSE else cfg$threads)
rownames(trk) <- ids; colnames(trk) <- c("input", "filtered")
ok <- file.exists(flF) & trk[, "filtered"] > 0                # samples that still have reads
if (any(!ok)) message("No reads left after filtering: ", paste(ids[!ok], collapse = ", "))

## ---- 4. Error rates and denoising ------------------------------------------
set.seed(123)
errF <- learnErrors(flF[ok], multithread = cfg$threads, randomize = TRUE)
errR <- learnErrors(flR[ok], multithread = cfg$threads, randomize = TRUE)
ggsave(file.path(cfg$out_dir, "error_rates_R1.png"), plotErrors(errF, nominalQ = TRUE), width = 8, height = 8, dpi = 150)
ggsave(file.path(cfg$out_dir, "error_rates_R2.png"), plotErrors(errR, nominalQ = TRUE), width = 8, height = 8, dpi = 150)
ddF <- as_list(dada(flF[ok], err = errF, multithread = cfg$threads, pool = cfg$pool, verbose = 0))
ddR <- as_list(dada(flR[ok], err = errR, multithread = cfg$threads, pool = cfg$pool, verbose = 0))

## ---- 5. Merge and finish -------------------------------------------------------
mg <- mergePairs(ddF, flF[ok], ddR, flR[ok])
if (is.data.frame(mg)) mg <- list(mg)
names(mg) <- ids[ok]
seqtab <- makeSequenceTable(mg); rownames(seqtab) <- ids[ok]
message("ASV lengths:"); print(table(nchar(getSequences(seqtab))))
track <- cbind(trk, denoised = 0, merged = 0)
track[ok, "denoised"] <- sapply(ddF, n_reads); track[ok, "merged"] <- sapply(mg, n_reads)
if (sum(track[, "merged"]) < 0.5 * sum(track[, "filtered"]))
  warning("Less than half of the reads merged: trunc_len is probably too short for your amplicon.")
finish_dada2(seqtab, cfg, track)

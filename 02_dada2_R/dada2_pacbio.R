## =====================================================================
##  DADA2 in R: PacBio HiFi full-length 16S FASTQ -> ASV table, taxonomy, tree
##  Based on the DADA2 PacBio workflow (Callahan et al. 2019) and on the lab tutorial
##  of Luke Comer (2022).
##  Terminal : Rscript 02_dada2_R/dada2_pacbio.R config/my_pacbio_study.R
## =====================================================================
suppressPackageStartupMessages({ library(dada2); library(ggplot2) })
source("02_dada2_R/dada2_functions.R")
cfg <- load_config("config/dada2_pacbio_template.R")
nop <- file.path(cfg$out_dir, "noprimers"); filt <- file.path(cfg$out_dir, "filtered")
for (d in c(nop, filt)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

## ---- 1. Files, primer removal, orientation ----------------------------------
fn  <- sort(list.files(cfg$fastq_dir, full.names = TRUE)); fn <- fn[endsWith(fn, cfg$pattern)]
stopifnot("No files found: check fastq_dir and pattern" = length(fn) > 0)
ids <- substr(basename(fn), 1, nchar(basename(fn)) - nchar(cfg$pattern))
np  <- setNames(file.path(nop,  paste0(ids, ".fastq.gz")), ids)
fl  <- setNames(file.path(filt, paste0(ids, ".fastq.gz")), ids)
prim <- removePrimers(fn, np, primer.fwd = cfg$primer_F, primer.rev = rc(cfg$primer_R), orient = TRUE, verbose = FALSE)
if (is.null(dim(prim))) prim <- matrix(prim, 1)

## ---- 2. Read lengths (expect one peak near 1450-1500 bp) and filter ------------
lens <- unlist(lapply(np[file.exists(np)], function(f) nchar(getSequences(f))))
ggsave(file.path(cfg$out_dir, "read_lengths.png"),
       ggplot(data.frame(bp = lens), aes(bp)) + geom_histogram(bins = 100, fill = "#0072B2") +
         labs(x = "Read length (bp)", y = "Reads") + theme_bw(), width = 7, height = 4, dpi = 150)
trk <- filterAndTrim(np, fl, minQ = 3, minLen = cfg$min_len, maxLen = cfg$max_len, maxN = 0, rm.phix = FALSE,
                     maxEE = cfg$max_ee, multithread = if (.Platform$OS.type == "windows") FALSE else cfg$threads)
track <- cbind(input = prim[, 1], primers_found = prim[, 2], filtered = trk[, 2]); rownames(track) <- ids
ok <- file.exists(fl) & track[, "filtered"] > 0

## ---- 3. Error rates and denoising ------------------------------------------------
drp <- as_list(derepFastq(fl[ok])); names(drp) <- ids[ok]
set.seed(123)
err <- learnErrors(drp, errorEstimationFunction = PacBioErrfun, BAND_SIZE = 32, multithread = cfg$threads)
ggsave(file.path(cfg$out_dir, "error_rates.png"), plotErrors(err), width = 8, height = 8, dpi = 150)
dd <- as_list(dada(drp, err = err, BAND_SIZE = 32, multithread = cfg$threads, pool = cfg$pool, verbose = 0))
seqtab <- makeSequenceTable(dd); rownames(seqtab) <- ids[ok]
track <- cbind(track, denoised = 0); track[ok, "denoised"] <- sapply(dd, n_reads)
finish_dada2(seqtab, cfg, track)

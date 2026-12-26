# Functions shared by the Illumina and the PacBio DADA2 scripts.

# Read the config file given on the command line, or `config_file` when run in RStudio.
load_config <- function(default) {
  a <- commandArgs(trailingOnly = TRUE)
  f <- if (length(a)) a[1] else if (exists("config_file")) config_file else default
  message("Config: ", f); e <- new.env(); sys.source(f, e); e$cfg
}
n_reads <- function(x) sum(dada2::getUniques(x))
as_list <- function(x) if (inherits(x, c("dada", "derep"))) list(x) else x    # one sample -> list

# Sequence table -> chimera removal -> taxonomy -> tree -> the same files as the QIIME 2 export
finish_dada2 <- function(seqtab, cfg, track) {
  out <- cfg$out_dir
  nochim <- dada2::removeBimeraDenovo(seqtab, method = "consensus", multithread = cfg$threads, verbose = TRUE)
  track  <- cbind(track, non_chimeric = rowSums(nochim)[rownames(track)])
  track[is.na(track)] <- 0
  message(sprintf("Reads kept after chimera removal: %.1f %%", 100 * sum(nochim) / sum(seqtab)))

  message("Taxonomy ...")
  set.seed(123)
  tax <- dada2::assignTaxonomy(nochim, cfg$reference, minBoot = cfg$min_boot, multithread = cfg$threads)
  ids <- sprintf("ASV%04d", seq_len(ncol(nochim)))
  seqs <- colnames(nochim)

  write.tsv <- function(x, f) write.table(x, file.path(out, f), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
  tab <- data.frame(`Feature ID` = ids, t(nochim), check.names = FALSE)
  write.tsv(tab, "feature-table.tsv")
  names(tab)[1] <- "#OTU ID"; write.tsv(tab, "feature-table-plain.tsv")          # for PICRUSt2
  pre <- c("d", "p", "c", "o", "f", "g", "s")[seq_len(ncol(tax))]
  lin <- apply(tax, 1, function(z) { z <- z[!is.na(z)]; paste0(pre[seq_along(z)], "__", z, collapse = "; ") })
  lin[rowSums(!is.na(tax)) == 0] <- "Unassigned"
  write.tsv(data.frame(`Feature ID` = ids, Taxon = lin, check.names = FALSE), "taxonomy.tsv")
  writeLines(paste0(">", ids, "\n", seqs), file.path(out, "rep-seqs.fasta"))
  write.tsv(data.frame(`sample-id` = rownames(track), track, check.names = FALSE), "read-tracking.tsv")
  saveRDS(list(seqtab = nochim, taxonomy = tax), file.path(out, "dada2_objects.rds"))

  # Neighbour-joining tree, midpoint rooted. (The QIIME 2 route uses MAFFT + FastTree.)
  message("Tree ...")
  dna <- Biostrings::DNAStringSet(setNames(seqs, ids))
  aln <- DECIPHER::AlignSeqs(dna, processors = cfg$threads, verbose = FALSE)
  d   <- phangorn::dist.ml(phangorn::phyDat(as(aln, "matrix"), type = "DNA"))
  tr  <- phangorn::midpoint(ape::nj(d)); tr$edge.length <- pmax(tr$edge.length, 0)
  ape::write.tree(tr, file.path(out, "tree.nwk"))
  print(track)
  message("Done: ", length(ids), " ASVs in ", nrow(nochim), " samples. Files are in ", out)
}

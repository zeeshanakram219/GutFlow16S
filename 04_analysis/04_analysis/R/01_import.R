## Import, contamination check and preparation of one experiment

RANKS <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")

qza_data <- function(f) {                       # a .qza is a zip file: return its data folder
  d <- tempfile(); unzip(f, exdir = d); list.files(d, pattern = "^data$", recursive = TRUE, include.dirs = TRUE, full.names = TRUE)[1]
}
read_table_any <- function(f) {
  if (grepl("[.]qza$", f)) f <- file.path(qza_data(f), "feature-table.biom")
  if (grepl("[.]biom$", f)) return(as(biomformat::biom_data(biomformat::read_biom(f)), "matrix"))
  skip <- as.integer(grepl("^# Constructed", readLines(f, 1)))
  as.matrix(read.delim(f, skip = skip, row.names = 1, check.names = FALSE, comment.char = ""))
}
read_metadata <- function(f) {
  m <- if (grepl("[.]xlsx?$", f)) as.data.frame(read_excel(f, col_types = "text")) else
    read.delim(f, check.names = FALSE, comment.char = "", colClasses = "character", na.strings = c("", "NA"))
  m <- m[!grepl("^#q2:", m[[1]]), ]
  rownames(m) <- trimws(m[[1]])
  type.convert(m[, -1, drop = FALSE], as.is = TRUE)
}
split_taxonomy <- function(taxon, ids) {        # works for SILVA (d__), Greengenes (k__) and plain names
  m <- t(sapply(strsplit(taxon, ";"), function(z) { z <- trimws(sub("^\\s*[A-Za-z]_[0-9]*_+", "", z)); z[RANKS |> seq_along()] }))
  m[m %in% c("", "NA", "Unassigned")] <- NA
  dimnames(m) <- list(ids, RANKS); as.data.frame(m)
}
label_genus <- function(tax) {                  # unclassified genera get the nearest higher rank
  g <- tax$Genus
  for (r in c("Family", "Order", "Class", "Phylum", "Kingdom")) {
    i <- is.na(g) & !is.na(tax[[r]]); g[i] <- paste0("Unclassified_", tax[[r]][i]) }
  replace_na(g, "Unassigned")
}

import_data <- function(cfg) {
  meta <- read_metadata(cfg$metadata)
  need <- c(cfg$group, cfg$block, cfg$split_by, cfg$control_col, names(cfg$parameters))
  miss <- setdiff(need, names(meta))
  if (length(miss)) stop("Not found in the metadata: ", paste(miss, collapse = ", "))
  tree <- NULL
  counts <- is.null(cfg$genus_table)

  if (counts) {
    otu <- read_table_any(cfg$feature_table)
    tf  <- if (grepl("[.]qza$", cfg$taxonomy)) file.path(qza_data(cfg$taxonomy), "taxonomy.tsv") else cfg$taxonomy
    tx  <- read.delim(tf, check.names = FALSE, quote = "", colClasses = "character")
    tax <- split_taxonomy(tx$Taxon, tx[[1]])
    if (!all(rownames(otu) %in% rownames(tax))) stop("Some ASVs have no taxonomy: do both files come from the same run?")
    tax <- tax[rownames(otu), ]
    if (!is.null(cfg$tree)) {
      tree <- ape::read.tree(if (grepl("[.]qza$", cfg$tree)) file.path(qza_data(cfg$tree), "tree.nwk") else cfg$tree)
      if (!all(rownames(otu) %in% tree$tip.label)) stop("Some ASVs are not in the tree: do both files come from the same run?")
    }
  } else {
    gx <- if (grepl("[.]xlsx?$", cfg$genus_table)) as.data.frame(read_excel(cfg$genus_table)) else
      read.delim(cfg$genus_table, check.names = FALSE)
    otu <- as.matrix(gx[, intersect(names(gx), rownames(meta))]); storage.mode(otu) <- "double"
    tax <- as.data.frame(matrix(NA_character_, nrow(gx), 7, dimnames = list(NULL, RANKS)))
    for (r in intersect(RANKS, names(gx))) tax[[r]] <- na_if(as.character(gx[[r]]), "")
    rownames(otu) <- rownames(tax) <- sprintf("T%04d", seq_len(nrow(gx)))
  }
  common <- intersect(colnames(otu), rownames(meta))
  if (!length(common)) stop("No sample ID is the same in the table and in the metadata")
  only <- c(setdiff(colnames(otu), common), setdiff(rownames(meta), common))
  if (length(only)) message("Not in both table and metadata, left out: ", paste(only, collapse = ", "))
  otu <- otu[, common]; meta <- meta[common, , drop = FALSE]
  tax$Genus <- label_genus(tax)

  log <- data.frame(Step = "Input", Samples = ncol(otu), Features = nrow(otu), Total = sum(otu))
  add <- function(s) log <<- rbind(log, data.frame(Step = s, Samples = ncol(otu), Features = sum(rowSums(otu) > 0), Total = sum(otu)))

  # Plant and host reads, and features that are not Bacteria / Archaea
  all_r <- apply(tax[, RANKS[1:6]], 1, paste, collapse = ";")
  keep <- tax$Kingdom %in% c("Bacteria", "Archaea") & !grepl("chloroplast|mitochondria", all_r, ignore.case = TRUE)
  otu <- otu[keep, , drop = FALSE]; tax <- tax[keep, ]; add("Without chloroplast, mitochondria and non-bacterial reads")

  # Contaminants: more often present in the negative controls than in the samples
  if (!is.null(cfg$control_col)) {
    neg <- meta[[cfg$control_col]] %in% cfg$control_value
    if (!any(neg)) stop("No negative controls found: check control_col and control_value")
    if (counts) {
      dc <- decontam::isContaminant(t(otu), neg = neg, method = "prevalence", threshold = 0.5)
      bad <- rownames(otu) %in% rownames(dc)[dc$contaminant %in% TRUE]
      save_xlsx(list(Contaminants = data.frame(ASV = rownames(otu), tax, dc,
          Reads_in_samples = rowSums(otu[, !neg]), Reads_in_negatives = rowSums(otu[, neg, drop = FALSE]))[bad, ]),
        file.path(cfg$out_dir, "0_Contaminants_decontam.xlsx"))
      cat("Contaminants removed:", sum(bad), "ASVs (", paste(unique(tax$Genus[bad]), collapse = ", "), ")\n")
    } else bad <- rep(FALSE, nrow(otu))
    otu <- otu[!bad, !neg, drop = FALSE]; tax <- tax[!bad, ]; meta <- meta[!neg, , drop = FALSE]
    add("Without contaminants and negative controls")
  }
  if (counts) {
    low <- colSums(otu) < cfg$min_reads
    if (any(low)) message("Removed, fewer than ", cfg$min_reads, " reads: ", paste(colnames(otu)[low], collapse = ", "))
    otu <- otu[, !low, drop = FALSE]; meta <- meta[!low, , drop = FALSE]; add("Without samples below min_reads")
  } else otu <- to_pct(otu)
  save_xlsx(list(Filtering = log), file.path(cfg$out_dir, "0_Filtering_log.xlsx")); print(log)

  seen <- unique(as.character(meta[[cfg$group]]))
  gone <- setdiff(na.omit(seen), c(cfg$group_levels, cfg$show_only)); lack <- setdiff(cfg$group_levels, seen)
  if (length(lack)) stop("group_levels not found in column '", cfg$group, "': ", paste(lack, collapse = ", "))
  if (length(gone)) message("Groups not in group_levels, left out: ", paste(gone, collapse = ", "))
  ps <- phyloseq(otu_table(otu, taxa_are_rows = TRUE), tax_table(as.matrix(tax)), sample_data(meta))
  if (!is.null(tree)) ps <- merge_phyloseq(ps, phy_tree(ape::multi2di(tree, random = FALSE)))  # UniFrac needs a bifurcating tree
  prune_taxa(taxa_sums(ps) > 0, ps)
}

## One experiment: samples, groups, blocks, colours, genus table
make_experiment <- function(ps, cfg, samples, name) {
  if (!is.null(name)) cat("\n=====================", name, "=====================\n")
  g_all <- setNames(as.character(get_variable(ps, cfg$group)), sample_names(ps))
  pick  <- function(lv) { s <- samples[g_all[samples] %in% lv]; prune_samples(s, ps) }
  p <- pick(cfg$group_levels); p <- prune_taxa(taxa_sums(p) > 0, p)
  grp <- droplevels(factor(g_all[sample_names(p)], levels = cfg$group_levels)); names(grp) <- NULL
  if (nlevels(grp) < 2) stop("At least two groups are needed")
  meta <- data.frame(sample_data(p), check.names = FALSE)
  blk  <- if (is.null(cfg$block)) NULL else factor(meta[[cfg$block]])
  if (!is.null(blk) && nlevels(blk) < 2) blk <- NULL
  cols <- cfg$group_colours
  if (is.null(cols)) cols <- setNames(rep_len(c("#0072B2", "#E69F00", "#009E73", "#CC3311", "#CC79A7", "#56B4E9", "#7A5C00", "#666666"),
                                              length(cfg$group_levels)), cfg$group_levels)
  dir <- if (is.null(name)) cfg$out_dir else file.path(cfg$out_dir, name)
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  counts <- is.null(cfg$genus_table)
  x <- list(ps = p, cfg = cfg, meta = meta, grp = grp, blk = blk, cols = cols[levels(grp)], dir = dir, counts = counts,
            smp = sample_names(p), name = name)
  x$ps_show <- if (is.null(cfg$show_only)) p else { q <- pick(c(cfg$group_levels, cfg$show_only)); prune_taxa(taxa_sums(q) > 0, q) }
  x$gen <- rank_table(p, "Genus")                            # genus x sample, reads (or %)
  x$rel <- to_pct(x$gen)                                     # genus x sample, %
  if (counts) {
    x$depth <- if (is.null(cfg$rarefy_depth)) min(sample_sums(p)) else cfg$rarefy_depth
    x$ps_r  <- rarefy_even_depth(p, sample.size = x$depth, rngseed = 123, replace = FALSE, trimOTUs = TRUE, verbose = FALSE)
    if (nsamples(x$ps_r) < nsamples(p)) stop("rarefy_depth is higher than the reads of some samples: lower it, or raise min_reads")
  }
  cat(nsamples(p), "samples,", ntaxa(p), if (counts) "ASVs," else "taxa,", nrow(x$rel), "genera; groups:",
      paste0(levels(grp), " (n=", table(grp), ")", collapse = ", "), if (counts) paste0("; rarefied to ", x$depth, " reads"), "\n")
  x
}
rank_table <- function(ps, rank) {
  lab <- as.character(tax_table(ps)[, rank]); lab[is.na(lab)] <- "Unclassified"
  rowsum(as(otu_table(ps), "matrix"), lab)
}

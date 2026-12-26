## Composition (phylum, genus) and core microbiome

PAL20 <- c("#1f77b4","#aec7e8","#ff7f0e","#ffbb78","#2ca02c","#98df8a","#d62728","#ff9896","#9467bd","#c5b0d5","#8c564b","#c49c94",
           "#e377c2","#f7b6d2","#bcbd22","#dbdb8d","#17becf","#9edae5","#393b79","#637939","#8c6d31","#843c39","#7b4173","#3182bd")

step_taxonomy <- function(x) {
  for (rank in c("Phylum", "Genus")) {
    if (all(is.na(tax_table(x$ps)[, rank]))) next                  # e.g. a genus table without a phylum column
    n_top <- if (rank == "Genus") min(x$cfg$top_genera, length(PAL20)) else 10
    rel <- to_pct(rank_table(x$ps_show, rank)); st <- to_pct(rank_table(x$ps, rank))
    ord <- names(sort(rowMeans(st), decreasing = TRUE)); ord <- c(ord, setdiff(rownames(rel), ord)); top <- head(ord, n_top)
    top_m <- rel[top, , drop = FALSE]
    if (length(ord) > n_top) top_m <- rbind(top_m, Others = colSums(rel[setdiff(ord, top), , drop = FALSE]))
    g_show <- setNames(factor(get_variable(x$ps_show, x$cfg$group), levels = c(levels(x$grp), x$cfg$show_only)), sample_names(x$ps_show))
    long <- as.data.frame(top_m) %>% rownames_to_column("taxon") %>% pivot_longer(-taxon, names_to = "sample", values_to = "pct") %>%
      mutate(treatment = g_show[sample], taxon = factor(taxon, levels = rownames(top_m)), sample = factor(sample, levels = nat_order(colnames(rel))))
    fill <- scale_fill_manual(values = c(setNames(PAL20[seq_along(top)], top), Others = "grey85"), labels = function(v) gsub("_", " ", v), name = rank)
    lgd <- theme(legend.text = element_text(face = if (rank == "Genus") "italic" else "plain", size = 9))
    ttl <- if (length(ord) > n_top) paste0("Top ", n_top, if (rank == "Genus") " genera" else " phyla") else if (rank == "Genus") "Genera" else "Phyla"
    gs <- ggplot(long, aes(sample, pct, fill = taxon)) + geom_col(width = .92) + facet_grid(~treatment, scales = "free_x", space = "free_x") +
      fill + labs(x = NULL, y = "Relative abundance (%)", title = ttl) + scale_y_continuous(expand = c(0, 0)) + theme_16s(11) + lgd +
      theme(axis.text.x = element_text(angle = 90, vjust = .5, size = 8)) + guides(fill = guide_legend(ncol = 1))
    mean_sd <- long %>% group_by(treatment, taxon) %>% summarise(Mean = mean(pct), SD = sd(pct), n = n(), .groups = "drop")
    gm <- ggplot(mean_sd, aes(treatment, Mean, fill = taxon)) + geom_col(width = .75) + fill + scale_y_continuous(expand = c(0, 0)) +
      labs(x = NULL, y = "Mean relative abundance (%)", title = ttl) + theme_16s() + lgd + guides(fill = guide_legend(ncol = 1))
    save_png(x, paste0("3_Taxonomy_", rank, "_per_sample.png"), gs, 12, if (rank == "Genus") 6.5 else 5)
    save_png(x, paste0("3_Taxonomy_", rank, "_per_group.png"), gm, 7.5, if (rank == "Genus") 6.5 else 5)
    save_xlsx(list(Top_mean_SD = mean_sd %>% pivot_wider(names_from = treatment, values_from = c(Mean, SD, n)),
                   Tests_all_taxa = test_features(st, x),
                   All_taxa_per_sample = as.data.frame(rel[ord, , drop = FALSE]) %>% rownames_to_column(rank)),
              path(x, paste0("3_Taxonomy_", rank, ".xlsx")))
  }
  x
}

step_core <- function(x) {
  ok <- x$rel >= x$cfg$core_abund
  prev <- sapply(levels(x$grp), function(g) rowMeans(ok[, x$grp == g, drop = FALSE])) * 100
  is_core <- prev >= x$cfg$core_prev * 100
  tab <- data.frame(Genus = rownames(prev), prev, Core_in = apply(is_core, 1, function(v) paste(colnames(is_core)[v], collapse = ", ")),
                    Groups = rowSums(is_core), Mean_abundance = rowMeans(x$rel), check.names = FALSE) %>% arrange(desc(Groups), desc(Mean_abundance))
  save_xlsx(list(Prevalence_and_core = tab), path(x, "4_Core_genera.xlsx"))
  cat("Core genera in all groups:", sum(tab$Groups == nlevels(x$grp)), "of", nrow(tab), "\n")
  show <- tab %>% filter(Groups > 0) %>% slice_head(n = 40)
  if (!nrow(show)) return(x)
  d <- show %>% select(Genus, all_of(levels(x$grp))) %>% pivot_longer(-Genus, names_to = "treatment", values_to = "prev") %>%
    mutate(Genus = factor(Genus, levels = rev(show$Genus)), treatment = factor(treatment, levels = levels(x$grp)), core = prev >= x$cfg$core_prev * 100)
  g <- ggplot(d, aes(treatment, Genus, fill = prev)) + geom_tile(colour = "white") +
    geom_text(aes(label = sprintf("%.0f", prev), colour = prev > 60, fontface = ifelse(core, "bold", "plain")), size = 3) +
    scale_colour_manual(values = c("grey20", "white"), guide = "none") + scale_fill_gradient(low = "#F2F6FA", high = "#08519C", limits = c(0, 100), name = "Samples (%)") +
    scale_y_discrete(labels = function(v) gsub("_", " ", v)) +
    labs(x = NULL, y = NULL, title = "Core genera", subtitle = paste0("% of samples with at least ", x$cfg$core_abund, "% abundance; bold = core (>= ", x$cfg$core_prev * 100, "%)")) +
    theme_16s() + theme(axis.text.y = element_text(face = "italic"), panel.grid = element_blank())
  save_png(x, "4_Core_genera.png", g, 7, max(3.5, .24 * nrow(show) + 1.6)); x
}

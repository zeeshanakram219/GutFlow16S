## Predicted functions: MetaCyc pathways from PICRUSt2

load_pathways <- function(x) {
  p <- as.data.frame(read_tsv(x$cfg$pathways, show_col_types = FALSE, progress = FALSE))
  miss <- setdiff(x$smp, names(p)); if (length(miss)) stop("Samples missing in the pathway table: ", paste(miss, collapse = ", "))
  m <- as.matrix(p[, x$smp]); rownames(m) <- p[[1]]
  desc <- if ("description" %in% names(p)) setNames(p$description, p[[1]]) else setNames(p[[1]], p[[1]])
  m <- m[rowSums(m) > 0, ]; desc <- desc[rownames(m)]; desc[is.na(desc)] <- names(desc)[is.na(desc)]
  list(m = m, rel = to_pct(m), clr = clr(m), desc = desc)
}

step_function <- function(x) {
  if (is.null(x$cfg$pathways)) { cat("Skipped: no pathway table in the config\n"); return(x) }
  pw <- load_pathways(x); x$pw <- pw
  # PCA on CLR values = Aitchison distance
  pca <- prcomp(t(pw$clr)); ve <- 100 * pca$sdev^2 / sum(pca$sdev^2); st <- permanova(dist(t(pw$clr)), x, "Aitchison")
  save_png(x, "6a_Function_PCA.png", ordination_plot(x, pca$x, sprintf("PC1 (%.1f%%)", ve[1]), sprintf("PC2 (%.1f%%)", ve[2]),
           "Predicted MetaCyc pathways (PCA, CLR)", st$label), 7, 5)

  hi <- rownames(pw$rel)[rowMeans(pw$rel) > x$cfg$func_cut]; ttl <- paste0("Pathways with mean abundance > ", x$cfg$func_cut, "% (row z-score)")
  if (length(hi) < 10) { hi <- names(sort(rowMeans(pw$rel), decreasing = TRUE))[seq_len(min(30, nrow(pw$rel)))]; ttl <- paste("Top", length(hi), "most abundant pathways (row z-score)") }
  hm <- pw$rel[hi[apply(pw$rel[hi, ], 1, sd) > 0], ]; rownames(hm) <- paste0(str_trunc(pw$desc[rownames(hm)], 60), " (", rownames(hm), ")")
  ann <- data.frame(Treatment = x$grp, row.names = x$smp); ac <- list(Treatment = x$cols)
  if (!is.null(x$blk)) { ann$Block <- x$blk; ac$Block <- setNames(grey(seq(.85, .25, length.out = nlevels(x$blk))), levels(x$blk)) }
  pheatmap(hm, scale = "row", clustering_method = "ward.D2", annotation_col = ann, annotation_colors = ac, border_color = NA,
           color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100), fontsize_row = 8, fontsize_col = 8, main = ttl,
           filename = path(x, "6b_Function_heatmap.png"), width = 13, height = .2 * nrow(hm) + 3)

  s <- test_features(pw$rel[rowMeans(pw$rel > 0) >= .5, ], x) %>% mutate(description = pw$desc[feature], .after = feature) %>% rename(pathway = feature)
  sig <- s$pathway[s$KW_FDR_BH < x$cfg$alpha]; x$pw$tests <- s
  show <- if (length(sig)) head(sig, 12) else head(s$pathway, 12)
  long <- as.data.frame(t(pw$rel[unique(c(sig, show)), , drop = FALSE])) %>% mutate(treatment = x$grp)
  if (!is.null(x$blk)) long$block <- x$blk
  long <- long %>% pivot_longer(any_of(rownames(pw$rel)), names_to = "measure", values_to = "value")
  save_xlsx(list(Tests = s, Dunn_significant_BH = if (length(sig)) dunn_table(long %>% filter(measure %in% sig)) else data.frame(),
                 PERMANOVA = st$perm, PERMDISP = st$disp, Rel_abundance = data.frame(pathway = rownames(pw$rel), description = pw$desc, pw$rel, check.names = FALSE)),
            path(x, "6_Function_pathways.xlsx"))
  lab <- s %>% filter(pathway %in% show) %>% mutate(l = paste0(str_wrap(description, 34), "\nFDR ", fmt_p(KW_FDR_BH)))
  g <- ggplot(long %>% filter(measure %in% show) %>% mutate(measure = factor(measure, levels = show, labels = make.unique(lab$l[match(show, lab$pathway)]))), aes(treatment, value)) +
    geom_boxplot(aes(fill = treatment), outlier.shape = NA, alpha = .75) + jitter_points(x, 1.2) + facet_wrap(~measure, scales = "free_y", ncol = 4) +
    scale_fill_manual(values = x$cols, guide = "none") + labs(x = NULL, y = "Relative abundance (%)", title = "Predicted pathways",
      subtitle = if (length(sig)) paste0("Kruskal-Wallis FDR < ", x$cfg$alpha, ": ", length(show), " of ", length(sig), " shown") else "No pathway is significant after FDR correction; the 12 with the smallest raw P are shown") +
    theme_16s(10) + tilt + theme(strip.text = element_text(size = 8))
  save_png(x, "6c_Function_pathways.png", g, 12, 2.6 * ceiling(length(show) / 4) + 1.2)
  cat(length(sig), "of", nrow(s), "pathways with FDR <", x$cfg$alpha, "\n"); x
}

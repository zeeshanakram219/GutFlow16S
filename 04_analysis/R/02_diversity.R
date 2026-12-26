## Rarefaction curves, alpha diversity, beta diversity

step_rarefaction <- function(x) {
  if (!x$counts) { cat("Skipped: needs read counts\n"); return(x) }
  m <- t(as(otu_table(x$ps), "matrix"))
  d <- map_dfr(rownames(m), function(s) {
    n <- unique(round(c(seq(1, sum(m[s, ]), length.out = 40), sum(m[s, ]))))
    data.frame(sample = s, reads = n, ASVs = as.numeric(rarefy(m[s, , drop = FALSE], n)))
  }) %>% mutate(treatment = x$grp[match(sample, x$smp)])
  g <- ggplot(d, aes(reads, ASVs, group = sample, colour = treatment)) + geom_line(alpha = .8) +
    geom_vline(xintercept = x$depth, lty = 2, colour = "grey40") + scale_colour_manual(values = x$cols, name = x$cfg$group) +
    labs(x = "Reads", y = "Expected number of ASVs", title = "Rarefaction curves",
         subtitle = paste0("Dashed line: depth used for diversity (", x$depth, " reads)")) + theme_16s()
  save_png(x, "0_Rarefaction_curves.png", g, 7, 4.5); x
}

# Faith's phylogenetic diversity, root included (same as picante::pd)
faith_pd <- function(otu, tree) {
  tree <- ape::reorder.phylo(tree, "postorder"); e <- tree$edge
  sapply(colnames(otu), function(s) {
    pres <- logical(length(tree$tip.label) + tree$Nnode)
    pres[match(rownames(otu)[otu[, s] > 0], tree$tip.label)] <- TRUE
    for (i in seq_len(nrow(e))) if (pres[e[i, 2]]) pres[e[i, 1]] <- TRUE
    sum(tree$edge.length[pres[e[, 2]]])
  })
}

step_alpha <- function(x) {
  if (x$counts) {
    a <- estimate_richness(x$ps_r, measures = c("Observed", "Chao1", "Shannon", "Simpson")); rownames(a) <- x$smp
    a$Pielou <- a$Shannon / log(a$Observed)
    if (!is.null(phy_tree(x$ps_r, errorIfNULL = FALSE))) a$Faith_PD <- faith_pd(as(otu_table(x$ps_r), "matrix"), phy_tree(x$ps_r))[x$smp]
    a$se.chao1 <- NULL; what <- paste0("ASV level, rarefied to ", x$depth, " reads")
  } else {
    m <- t(x$rel); a <- data.frame(Richness = rowSums(m > 0), Shannon = diversity(m), Simpson = diversity(m, "simpson"), row.names = x$smp)
    a$Pielou <- a$Shannon / log(a$Richness); what <- "genus level, relative abundance"
  }
  metrics <- names(a)
  alpha <- data.frame(SampleID = x$smp, treatment = x$grp, a, check.names = FALSE); if (!is.null(x$blk)) alpha$block <- x$blk
  long <- alpha %>% pivot_longer(all_of(metrics), names_to = "measure", values_to = "value") %>%
    mutate(measure = factor(measure, levels = metrics))
  test <- map_dfr(metrics, ~ data.frame(measure = .x, KW_P = kruskal.test(a[[.x]] ~ x$grp)$p.value, t(treat_anova(a[[.x]], x$grp, x$blk)))) %>%
    mutate(KW_FDR_BH = p.adjust(KW_P, "BH"), .after = KW_P) %>% mutate(ANOVA_FDR_BH = p.adjust(ANOVA_P, "BH"), .after = ANOVA_P)
  dunn <- dunn_table(long)
  summ <- long %>% group_by(measure, treatment) %>% summarise(n = n(), mean = mean(value), sd = sd(value), median = median(value), .groups = "drop")
  save_xlsx(list(Alpha_values = alpha, Tests = test, Dunn_pairwise_BH = dunn, Summary = summ), path(x, "1_Alpha_diversity.xlsx"))

  lab <- setNames(paste0(test$measure, "\nKW P ", fmt_p(test$KW_P), ", FDR ", fmt_p(test$KW_FDR_BH)), test$measure)
  g <- ggplot(long, aes(treatment, value)) + geom_boxplot(aes(fill = treatment), outlier.shape = NA, alpha = .75) + jitter_points(x) +
    facet_wrap(~measure, scales = "free_y", ncol = if (length(metrics) > 4) 3 else 4, labeller = labeller(measure = lab)) +
    scale_fill_manual(values = x$cols, guide = "none") + scale_y_continuous(expand = expansion(c(.05, .08))) +
    labs(x = NULL, y = NULL, title = "Alpha diversity", subtitle = what,
         caption = "KW: Kruskal-Wallis. Brackets: Dunn test, BH-adjusted, P < 0.05") + theme_16s() + tilt
  sig <- dunn %>% filter(p.adj < 0.05)
  if (nrow(sig)) {
    rng <- long %>% group_by(measure) %>% summarise(top = max(value), r = diff(range(value))) %>% mutate(measure = as.character(measure))
    sig <- sig %>% left_join(rng, by = "measure") %>% group_by(measure) %>%
      mutate(y.position = top + r * .12 * row_number()) %>% ungroup() %>% mutate(measure = factor(measure, levels = metrics))
    g <- g + stat_pvalue_manual(sig, label = "p.adj.signif", tip.length = .01)
  }
  save_png(x, "1_Alpha_diversity.png", g, 10, if (length(metrics) > 4) 7 else 4.5)
  print(test); x$alpha <- alpha; x
}

pairwise_permanova <- function(d, x) {
  dm <- as.matrix(d); cmb <- combn(levels(x$grp), 2)
  map_dfr(seq_len(ncol(cmb)), function(i) {
    k <- x$grp %in% cmb[, i]; df <- data.frame(g = droplevels(x$grp[k])); dd <- as.dist(dm[k, k])
    set.seed(123); a <- adonis2(dd ~ g, data = df, permutations = perms(x, x$blk[k]))
    data.frame(Comparison = paste(cmb[2, i], "vs", cmb[1, i]), F = a$F[1], R2 = a$R2[1], P = a$`Pr(>F)`[1])
  }) %>% mutate(P_adj_BH = p.adjust(P, "BH"))
}
## PERMANOVA + PERMDISP of one distance (used for beta diversity and for the pathways)
permanova <- function(d, x, name) {
  df <- data.frame(treatment = x$grp)
  set.seed(123); a <- adonis2(d ~ treatment, data = df, permutations = perms(x))
  set.seed(123); b <- permutest(betadisper(d, x$grp), permutations = perms(x))$tab
  tab <- data.frame(Distance = name, Test = paste0("Treatment", if (!is.null(x$blk)) " (permutations within block)"), F = a$F[1], R2 = a$R2[1], P = a$`Pr(>F)`[1])
  if (!is.null(x$blk)) {
    df$block <- x$blk
    set.seed(123); m <- adonis2(d ~ block + treatment, data = df, permutations = x$cfg$n_perm, by = "margin")
    tab <- rbind(tab, data.frame(Distance = name, Test = c("Block (marginal)", "Treatment (marginal, block in the model)"),
                                 F = m$F[1:2], R2 = m$R2[1:2], P = m$`Pr(>F)`[1:2]))
  }
  list(perm = tab, disp = data.frame(Distance = name, F = b$F[1], P = b$`Pr(>F)`[1],
         Meaning = ifelse(b$`Pr(>F)`[1] > .05, "Same spread in all groups: PERMANOVA shows a difference in position",
                          "Spread differs between groups: PERMANOVA may partly show this")),
       label = paste0("PERMANOVA R2 = ", sprintf("%.3f", a$R2[1]), ", P ", fmt_p(a$`Pr(>F)`[1]), " | PERMDISP P ", fmt_p(b$`Pr(>F)`[1])))
}
pcoa <- function(d) {
  p <- cmdscale(d, k = 2, eig = TRUE); pct <- 100 * p$eig[1:2] / sum(p$eig[p$eig > 0])
  list(xy = p$points, lab = sprintf("PCoA%d (%.1f%%)", 1:2, pct))
}

step_beta <- function(x) {
  if (x$counts) {
    m <- t(as(otu_table(x$ps_r), "matrix"))
    ds <- list(Bray_Curtis = vegdist(m, "bray"), Jaccard = vegdist(m, "jaccard", binary = TRUE))
    if (!is.null(phy_tree(x$ps_r, errorIfNULL = FALSE)))
      ds <- c(ds, list(Unweighted_UniFrac = UniFrac(x$ps_r, weighted = FALSE), Weighted_UniFrac = UniFrac(x$ps_r, weighted = TRUE)))
  } else ds <- list(Bray_Curtis = vegdist(t(x$rel), "bray"), Jaccard = vegdist(t(x$rel), "jaccard", binary = TRUE))
  st <- imap(ds, ~ permanova(.x, x, .y)); pc <- map(ds, pcoa)
  plots <- imap(ds, function(d, n) ordination_plot(x, pc[[n]]$xy, pc[[n]]$lab[1], pc[[n]]$lab[2], gsub("_", " ", n), st[[n]]$label))
  iwalk(plots, ~ save_png(x, paste0("2_Beta_", .y, ".png"), .x, 7, 5))
  save_png(x, "2_Beta_all_distances.png", ggarrange(plotlist = plots, ncol = 2, nrow = ceiling(length(plots) / 2),
           common.legend = TRUE, legend = "right"), 12, 4.6 * ceiling(length(plots) / 2))
  perm <- map_dfr(st, "perm")
  save_xlsx(list(PERMANOVA = perm, PERMDISP = map_dfr(st, "disp"),
                 Pairwise_PERMANOVA_BH = imap_dfr(ds, ~ cbind(Distance = .y, pairwise_permanova(.x, x))),
                 PCoA_coordinates = imap_dfr(pc, ~ data.frame(Distance = .y, SampleID = x$smp, treatment = x$grp, PCoA1 = .x$xy[, 1], PCoA2 = .x$xy[, 2]))),
            path(x, "2_Beta_diversity.xlsx"))
  print(perm); x
}

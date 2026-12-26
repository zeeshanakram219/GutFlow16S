## Differential abundance at genus level: LEfSe, ANCOM-BC2, MaAsLin2, and an overview

# Genus-level phyloseq. Group levels are L1, L2, ... inside the models, so any group name is safe.
genus_ps <- function(x) {
  tx <- as.data.frame(as(tax_table(x$ps), "matrix"))
  gt <- tx[match(rownames(x$gen), tx$Genus), RANKS[1:6]]; rownames(gt) <- rownames(x$gen)
  md <- data.frame(treatment = x$grp, trt = factor(paste0("L", as.integer(x$grp)), levels = paste0("L", seq_along(levels(x$grp)))), row.names = x$smp)
  if (!is.null(x$blk)) md$block <- factor(paste0("B", as.integer(x$blk)))
  phyloseq(otu_table(x$gen, taxa_are_rows = TRUE), tax_table(as.matrix(gt)), sample_data(md))
}
real_name <- function(x, v) levels(x$grp)[as.integer(sub("^.*L", "", v))]

step_lefse <- function(x) {
  suppressPackageStartupMessages(library(microbiomeMarker))
  p <- genus_ps(x); norm <- "CPM"
  if (!x$counts) { p <- transform_sample_counts(p, function(v) v * 1e4); norm <- "none" }
  set.seed(123)
  lef <- run_lefse(p, group = "treatment", norm = norm, taxa_rank = "Genus", multigrp_strat = FALSE,
                   kw_cutoff = x$cfg$alpha, wilcoxon_cutoff = x$cfg$alpha, lda_cutoff = x$cfg$lefse_lda)
  mk <- marker_table(lef)
  if (is.null(mk)) { note(x, "5a_LEfSe_NONE.txt", "No LEfSe markers at these cut-offs."); return(x) }
  mk <- data.frame(mk) %>% transmute(Genus = sub("^g__", "", feature), Enriched_in = factor(enrich_group, levels = levels(x$grp)),
                                     LDA = ef_lda, P = pvalue) %>% arrange(Enriched_in, desc(LDA))
  mk$P_FDR_BH <- p.adjust(mk$P, "BH")                       # extra information; LEfSe itself uses the raw P
  g <- ggplot(mk, aes(LDA, factor(Genus, levels = rev(Genus)), fill = Enriched_in)) + geom_col(width = .75) +
    scale_fill_manual(values = x$cols, name = "Enriched in") + scale_x_continuous(expand = expansion(c(0, .05))) +
    scale_y_discrete(labels = function(v) gsub("_", " ", v)) +
    labs(x = "LDA score (log10)", y = NULL, title = "LEfSe", subtitle = paste0("LDA > ", x$cfg$lefse_lda, ", Kruskal-Wallis P < ", x$cfg$alpha)) +
    theme_16s() + theme(axis.text.y = element_text(face = "italic", colour = "black"))
  save_png(x, "5a_LEfSe.png", g, 7.5, max(3, .28 * nrow(mk) + 1.6))

  ab <- as.data.frame(t(x$rel[mk$Genus, , drop = FALSE])) %>% mutate(treatment = x$grp)
  if (!is.null(x$blk)) ab$block <- x$blk
  ab <- ab %>% pivot_longer(all_of(mk$Genus), names_to = "Genus", values_to = "pct") %>% mutate(Genus = factor(Genus, levels = mk$Genus))
  g2 <- ggplot(ab, aes(treatment, pct)) + geom_boxplot(aes(fill = treatment), outlier.shape = NA, alpha = .75) + jitter_points(x, 1.2) +
    facet_wrap(~Genus, scales = "free_y", ncol = 5, labeller = labeller(Genus = function(v) gsub("_", " ", v))) + scale_fill_manual(values = x$cols, guide = "none") +
    labs(x = NULL, y = "Relative abundance (%)", title = "Relative abundance of the LEfSe genera", subtitle = "Ordered by enriched group, then by LDA score") +
    theme_16s(10) + tilt + theme(strip.text = element_text(face = "italic", size = 8))
  save_png(x, "5a_LEfSe_abundance.png", g2, 12, 2.3 * ceiling(nrow(mk) / 5) + 1.2)
  mean_sd <- test_features(x$rel[mk$Genus, , drop = FALSE], x)
  save_xlsx(list(LEfSe_markers = mk, RelAbund_mean_SD = mean_sd), path(x, "5a_LEfSe.xlsx"))
  cat(nrow(mk), "LEfSe genera\n"); x$lefse <- mk; x
}

## Forest plot shared by ANCOM-BC2 and MaAsLin2. d: Genus, Comparison, log2FC, SE, sig
forest <- function(x, d, title, subtitle, file) {
  d <- d %>% mutate(Genus = fct_reorder(Genus, log2FC, .fun = mean), Comparison = fct_inorder(Comparison),
                    Direction = factor(case_when(!sig ~ "Not significant", log2FC > 0 ~ "Higher", TRUE ~ "Lower"), levels = c("Higher", "Lower", "Not significant")))
  g <- ggplot(d, aes(log2FC, Genus, colour = Direction)) + geom_vline(xintercept = 0, lty = 2, colour = "grey50") +
    geom_segment(aes(x = log2FC - 1.96 * SE, xend = log2FC + 1.96 * SE, yend = Genus)) + geom_point(size = 2.2) +
    facet_wrap(~Comparison, ncol = 3) + scale_colour_manual(values = c(Higher = "#CC3311", Lower = "#0072B2", `Not significant` = "grey70"), name = NULL) +
    scale_y_discrete(labels = function(v) gsub("_", " ", v)) + labs(x = "log2 fold change (95% CI)", y = NULL, title = title, subtitle = subtitle) +
    theme_16s(11) + theme(axis.text.y = element_text(face = "italic", colour = "black"), legend.position = "bottom")
  rows <- ceiling(n_distinct(d$Comparison) / 3)
  save_png(x, file, g, 11, rows * (.24 * n_distinct(d$Genus) + 1) + 1.5)
}

step_ancombc2 <- function(x) {
  if (!x$counts) { cat("Skipped: ANCOM-BC2 needs read counts\n"); return(x) }
  suppressPackageStartupMessages(library(ANCOMBC))
  k <- nlevels(x$grp)
  set.seed(123)
  a <- ancombc2(data = genus_ps(x), assay_name = "counts", tax_level = NULL, fix_formula = if (is.null(x$blk)) "trt" else "trt + block",
                rand_formula = NULL, group = "trt", p_adj_method = "BH", pseudo_sens = TRUE, prv_cut = x$cfg$prevalence, lib_cut = 0, s0_perc = .05,
                struc_zero = TRUE, neg_lb = TRUE, alpha = x$cfg$alpha, n_cl = 1, global = k > 2, pairwise = k > 2, dunnet = FALSE, trend = FALSE,
                iter_control = list(tol = 1e-2, max_iter = 20, verbose = FALSE), em_control = list(tol = 1e-5, max_iter = 100),
                lme_control = NULL, mdfdr_control = list(fwer_ctrl_method = "holm", B = 100), verbose = FALSE)
  # Long table of the comparisons. ANCOM-BC2 gives natural logs: divided by log(2) here.
  r <- if (k > 2) a$res_pair else a$res
  long <- r %>% select(taxon, matches("^(lfc|se|p|q|passed_ss)_trt")) %>%
    pivot_longer(-taxon, names_to = c(".value", "cmp"), names_pattern = "^(lfc|se|p|q|passed_ss)_(trt.*)$") %>%
    mutate(A = real_name(x, sub("_trt.*", "", cmp)), B = ifelse(grepl("_trt", cmp), real_name(x, cmp), levels(x$grp)[1]),
           Comparison = paste(A, "vs", B), log2FC = lfc / log(2), SE = se / log(2), Genus = taxon, sig = q < x$cfg$alpha & passed_ss) %>%
    arrange(match(B, levels(x$grp)), match(A, levels(x$grp))) %>%
    select(Genus, Comparison, log2FC, SE, P = p, q, Passed_sensitivity = passed_ss, sig)
  gl <- NULL; hit <- unique(long$Genus[long$sig])
  if (k > 2) {
    gl <- a$res_global %>% mutate(robust = if ("diff_robust_abn" %in% names(.)) diff_robust_abn else diff_abn & passed_ss) %>% arrange(q_val)
    hit <- intersect(gl$taxon[gl$robust], hit)
  }
  z <- a$zero_ind; if (!is.null(z)) names(z)[-1] <- paste("Absent in", levels(x$grp)[seq_len(ncol(z) - 1)])
  save_xlsx(list(Comparisons = long, Global_test = gl, Robust_genera = data.frame(Genus = hit), Structural_zeros = z), path(x, "5b_ANCOMBC2.xlsx"))
  cat(length(hit), "robust ANCOM-BC2 genera\n"); x$ancom <- list(all = long, hit = hit)
  if (length(hit)) forest(x, long %>% filter(Genus %in% hit), "ANCOM-BC2",
      paste0("Genera significant in the global test and in a comparison (q < ", x$cfg$alpha, ", sensitivity check passed)"), "5b_ANCOMBC2.png")
  else note(x, "5b_ANCOMBC2_NONE.txt", "No robust ANCOM-BC2 genus.")
  x
}

step_maaslin2 <- function(x) {
  suppressPackageStartupMessages(library(Maaslin2))
  key <- data.frame(feature = sprintf("G%04d", seq_len(nrow(x$rel))), Genus = rownames(x$rel))
  feat <- as.data.frame(t(x$rel)); names(feat) <- key$feature
  md <- data.frame(trt = paste0("L", as.integer(x$grp)), row.names = x$smp); if (!is.null(x$blk)) md$block <- as.character(x$blk)
  capture.output(fit <- Maaslin2(input_data = feat, input_metadata = md, output = path(x, "5c_MaAsLin2_output"), fixed_effects = "trt",
      random_effects = if (is.null(x$blk)) NULL else "block", reference = "trt,L1", normalization = "TSS", transform = "LOG", analysis_method = "LM",
      min_prevalence = x$cfg$prevalence, min_abundance = 0, correction = "BH", max_significance = x$cfg$alpha,
      plot_heatmap = FALSE, plot_scatter = FALSE, cores = 1), type = "output")
  res <- fit$results %>% left_join(key, by = "feature") %>%
    mutate(level = real_name(x, value), Comparison = paste(level, "vs", levels(x$grp)[1]), sig = qval < x$cfg$alpha & abs(coef) >= x$cfg$maaslin_coef) %>%
    arrange(match(level, levels(x$grp)), qval) %>% select(Genus, Comparison, log2FC = coef, SE = stderr, P = pval, q = qval, sig)
  hit <- unique(res$Genus[res$sig %in% TRUE])
  save_xlsx(list(Significant = res %>% filter(sig), All_results = res), path(x, "5c_MaAsLin2.xlsx"))
  cat(length(hit), "MaAsLin2 genera\n"); x$maaslin <- list(all = res, hit = hit)
  sub <- paste0("q < ", x$cfg$alpha, " and |log2 fold change| >= ", x$cfg$maaslin_coef, if (!is.null(x$blk)) paste0("; ", x$cfg$block, " = random effect"))
  if (length(hit)) forest(x, res %>% filter(Genus %in% head(hit, 40)), "MaAsLin2", sub, "5c_MaAsLin2.png")
  else note(x, "5c_MaAsLin2_NONE.txt", "No genus passed the MaAsLin2 cut-offs.")
  x
}

## Which genera are found by more than one method?
step_overview <- function(x) {
  l <- list(LEfSe = as.character(x$lefse$Genus), `ANCOM-BC2` = x$ancom$hit, MaAsLin2 = x$maaslin$hit)
  l <- l[c("lefse", "ancombc2", "maaslin2") %in% x$cfg$steps & c(TRUE, x$counts, TRUE)]
  g_all <- unique(unlist(l)); if (!length(g_all)) { cat("No genera to compare\n"); return(x) }
  m <- sapply(l, function(v) g_all %in% v); m <- matrix(m, nrow = length(g_all), dimnames = list(g_all, names(l)))
  last <- tail(levels(x$grp), 1); ref <- levels(x$grp)[1]
  fc <- log2((rowMeans(x$rel[g_all, x$grp == last, drop = FALSE]) + .01) / (rowMeans(x$rel[g_all, x$grp == ref, drop = FALSE]) + .01))
  tab <- data.frame(Genus = g_all, m, Methods = rowSums(m), log2_ratio_of_means = fc, check.names = FALSE) %>% arrange(desc(Methods), desc(log2_ratio_of_means))
  names(tab)[ncol(tab)] <- paste0("log2 mean ", last, " / ", ref)
  save_xlsx(list(Overview = tab), path(x, "5d_Differential_overview.xlsx"))
  d <- tab %>% slice_head(n = 40) %>% mutate(Genus = factor(Genus, levels = rev(Genus))) %>% select(Genus, Methods, all_of(names(l))) %>%
    pivot_longer(all_of(names(l)), names_to = "Method", values_to = "found") %>% mutate(Method = factor(Method, levels = names(l)))
  g <- ggplot(d, aes(Method, Genus, fill = found)) + geom_tile(colour = "white", linewidth = 1) +
    scale_fill_manual(values = c(`TRUE` = "#0072B2", `FALSE` = "grey92"), labels = c(`TRUE` = "Significant", `FALSE` = "Not significant"), name = NULL) +
    scale_y_discrete(labels = function(v) gsub("_", " ", v)) + labs(x = NULL, y = NULL, title = "Genera found by each method",
      subtitle = "Results found by two or three methods are the safest") +
    theme_16s() + theme(axis.text.y = element_text(face = "italic"), panel.grid = element_blank())
  save_png(x, "5d_Differential_overview.png", g, 6.8, max(3, .25 * n_distinct(d$Genus) + 1.5)); print(tab, row.names = FALSE); x
}

## Spearman correlations: genera - parameters, genera - pathways, genera - genera; envfit
##
## Two versions of each correlation:
##  rho / q               all samples. A treatment that changes both variables gives a correlation too.
##  rho_within / q_within after removing the treatment and block means: the link inside the groups.

corr_one <- function(a, b) {
  ok <- complete.cases(a, b); if (sum(ok) < 5 || sd(a[ok]) == 0 || sd(b[ok]) == 0) return(c(rho = NA, p = NA, n = sum(ok)))
  t <- suppressWarnings(cor.test(a[ok], b[ok], method = "spearman")); c(rho = unname(t$estimate), p = t$p.value, n = sum(ok))
}
residual <- function(v, x) residuals(if (is.null(x$blk)) lm(v ~ x$grp, na.action = na.exclude) else lm(v ~ x$blk + x$grp, na.action = na.exclude))
corr_table <- function(A, B, x, same = FALSE) {             # A, B: features x samples
  rA <- t(apply(A, 1, residual, x)); rB <- t(apply(B, 1, residual, x))
  g <- expand_grid(a = rownames(A), b = rownames(B)); if (same) g <- g %>% filter(match(a, rownames(A)) < match(b, rownames(A)))
  g %>% bind_cols(map2_dfr(g$a, g$b, ~ corr_one(A[.x, ], B[.y, ]))) %>% mutate(q = p.adjust(p, "BH")) %>%
    bind_cols(map2_dfr(g$a, g$b, ~ corr_one(rA[.x, ], rB[.y, ])) %>% transmute(rho_within = rho, p_within = p, q_within = p.adjust(p, "BH")))
}
corr_heatmap <- function(x, t, rows, cols, file, title, w, h, labels = cols, col_ann = NULL, angle = 45) {
  m <- function(v) { z <- matrix(NA_real_, length(rows), length(cols), dimnames = list(rows, cols)); z[cbind(t$a, t$b)] <- t[[v]]
    if (identical(rows, cols)) z[cbind(t$b, t$a)] <- t[[v]]; z }
  r <- m("rho"); q <- m("q"); if (identical(rows, cols)) diag(r) <- 1; r[is.na(r)] <- 0
  ann <- if (is.null(x$enr)) NA else data.frame(Enriched_in = x$enr[rows], row.names = rows)
  rownames(q) <- NULL
  pheatmap(r, breaks = seq(-1, 1, length.out = 101), color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100), display_numbers = matrix(star(q), nrow(q)),
           number_color = "black", clustering_method = "ward.D2", cluster_rows = length(rows) > 2, cluster_cols = angle == 90 && length(cols) > 2, border_color = "grey90",
           annotation_row = ann, annotation_col = if (is.null(col_ann)) NA else ann, annotation_colors = list(Enriched_in = x$cols[levels(x$grp) %in% x$enr]),
           labels_row = gsub("_", " ", rows), labels_col = labels, angle_col = angle, fontsize_row = 9, fontsize_col = 9,
           main = paste0(title, "\n* q < 0.05, ** q < 0.01, *** q < 0.001"), filename = path(x, file), width = w, height = h)
}

step_correlations <- function(x) {
  # Genera: the LEfSe genera; without them, the 25 most abundant
  if (!is.null(x$lefse) && nrow(x$lefse) >= 3) { cg <- x$lefse$Genus; x$enr <- setNames(as.character(x$lefse$Enriched_in), cg); from <- "LEfSe genera" }
  else { cg <- names(sort(rowMeans(x$rel), decreasing = TRUE))[seq_len(min(25, nrow(x$rel)))]; x$enr <- NULL; from <- "most abundant genera" }
  G <- clr(x$rel)[cg, , drop = FALSE]; sheets <- list(); hgt <- .22 * length(cg) + 2.5
  nice <- function(t, B) { names(t)[1:2] <- c("Genus", B); t %>% arrange(q) }

  if (length(x$cfg$parameters)) {
    lab <- x$cfg$parameters; P <- t(as.matrix(x$meta[, names(lab), drop = FALSE])); storage.mode(P) <- "double"
    t1 <- corr_table(G, P, x); sheets$Genus_parameters <- nice(t1, "Parameter")
    corr_heatmap(x, t1, cg, names(lab), "7a_Correlation_parameters.png", paste("Spearman correlation:", from, "and parameters"), 8.5, hgt + 1, unname(lab))
    cat("Genus-parameter pairs q < 0.05:", sum(t1$q < .05, na.rm = TRUE), "of", nrow(t1), "| within groups:", sum(t1$q_within < .05, na.rm = TRUE), "\n")

    # Parameters on the Bray-Curtis PCoA; a missing value removes the sample for that parameter only
    pc <- pcoa(vegdist(t(x$rel), "bray"))
    ef <- map_dfr(names(lab), function(p) { ok <- !is.na(P[p, ]); set.seed(123)
      e <- envfit(pc$xy[ok, ], data.frame(v = P[p, ok]), permutations = perms(x, x$blk[ok]))$vectors
      data.frame(Parameter = p, Label = lab[[p]], n = sum(ok), PCoA1 = e$arrows[1], PCoA2 = e$arrows[2], r2 = unname(e$r), P = unname(e$pvals)) }) %>% mutate(q = p.adjust(P, "BH"))
    sheets$envfit <- ef; s <- .9 * max(abs(pc$xy)); ar <- ef %>% filter(q < .05) %>% mutate(X = PCoA1 * sqrt(r2) * s, Y = PCoA2 * sqrt(r2) * s)
    g <- ordination_plot(x, pc$xy, pc$lab[1], pc$lab[2], "Bray-Curtis PCoA (genus level) with parameters",
                         if (nrow(ar)) "Arrows: envfit q < 0.05; longer = stronger fit" else "No parameter fits the ordination (envfit q < 0.05)")
    if (nrow(ar)) g <- g + geom_segment(data = ar, aes(x = 0, y = 0, xend = X, yend = Y), inherit.aes = FALSE, arrow = arrow(length = unit(.2, "cm")), colour = "grey20") +
      geom_label_repel(data = ar, aes(X, Y, label = Label), inherit.aes = FALSE, size = 3.2, fill = alpha("white", .85), seed = 1, min.segment.length = 0)
    save_png(x, "7b_PCoA_parameters.png", g, 7.5, 5.5)
  }
  if (!is.null(x$pw$tests)) {
    cp <- head(x$pw$tests$pathway, x$cfg$corr_pathways); t2 <- corr_table(G, x$pw$clr[cp, , drop = FALSE], x)
    sheets$Genus_pathways <- nice(t2, "pathway") %>% mutate(description = x$pw$desc[pathway], .after = pathway)
    corr_heatmap(x, t2, cg, cp, "7c_Correlation_pathways.png", paste("Spearman correlation:", from, "and predicted pathways"), 11, hgt + 4.5, str_trunc(x$pw$desc[cp], 50), angle = 90)
  }
  t3 <- corr_table(G, G, x, same = TRUE); names(t3)[1:2] <- c("Genus_1", "Genus_2"); sheets$Genus_genus <- t3 %>% arrange(q)
  names(t3)[1:2] <- c("a", "b")
  corr_heatmap(x, t3, cg, cg, "7d_Correlation_genera.png", paste("Spearman correlation between", from), hgt + 3, hgt + 2, gsub("_", " ", cg), col_ann = TRUE, angle = 90)
  save_xlsx(sheets, path(x, "7_Correlations.xlsx")); x
}

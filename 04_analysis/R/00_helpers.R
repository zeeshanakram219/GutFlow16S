## Helpers used by all steps

read_config <- function(file) {
  cat("Config:", file, "\n")
  read1 <- function(f) { e <- new.env(); sys.source(f, e); e$cfg }
  def <- read1("config/analysis_template.R")
  def[c("feature_table", "taxonomy", "tree", "pathways")] <- list(NULL)      # no default input files
  usr <- read1(file)
  bad <- setdiff(names(usr), names(def))
  if (length(bad)) stop("Unknown option(s) in the config file: ", paste(bad, collapse = ", "))
  for (n in names(usr)) def[n] <- list(usr[[n]])
  dir.create(def$out_dir, recursive = TRUE, showWarnings = FALSE)
  def
}

save_xlsx <- function(lst, file) {
  wb <- createWorkbook()
  for (nm in names(lst)) {
    df <- as.data.frame(lst[[nm]]); sh <- substr(nm, 1, 31)
    if (ncol(df) == 0 || nrow(df) == 0) df <- data.frame(Note = "No results (nothing significant / not applicable)")
    addWorksheet(wb, sh); writeData(wb, sh, df)
    setColWidths(wb, sh, cols = seq_len(ncol(df)), widths = "auto"); freezePane(wb, sh, firstRow = TRUE)
  }
  saveWorkbook(wb, file, overwrite = TRUE)
}
path <- function(x, f) file.path(x$dir, f)
save_png <- function(x, f, g, w, h) ggsave(path(x, f), g, width = w, height = h, dpi = x$cfg$dpi, bg = "white", limitsize = FALSE)
note <- function(x, f, ...) { writeLines(paste0(...), path(x, f)); message(...) }

fmt_p <- function(p) ifelse(is.na(p), "= NA", ifelse(p < 0.001, "< 0.001", paste("=", sprintf("%.3f", p))))
star  <- function(q) ifelse(is.na(q), "", ifelse(q < 0.001, "***", ifelse(q < 0.01, "**", ifelse(q < 0.05, "*", ""))))
nat_order <- function(v) v[str_order(v, numeric = TRUE)]
clr <- function(m) { m <- m + min(m[m > 0]) / 2; apply(log(m), 2, function(v) v - mean(v)) }    # features x samples
to_pct <- function(m) sweep(m, 2, colSums(m), "/") * 100

## Permutations: within the block when there is one
perms <- function(x, blk = x$blk) if (is.null(blk)) x$cfg$n_perm else permute::how(nperm = x$cfg$n_perm, blocks = droplevels(blk))

## ANOVA for treatment, with the block in the model when there is one
treat_anova <- function(v, grp, blk) {
  tryCatch({
    a <- if (is.null(blk)) anova(lm(v ~ grp)) else anova(lm(v ~ blk + grp))
    c(ANOVA_P = a["grp", "Pr(>F)"], if (!is.null(blk)) c(ANOVA_block_P = a["blk", "Pr(>F)"]))
  }, error = function(e) c(ANOVA_P = NA_real_, if (!is.null(blk)) c(ANOVA_block_P = NA_real_)))
}

## Table of tests for a matrix (features x samples): Kruskal-Wallis and ANOVA, BH-FDR, group means
test_features <- function(m, x) {
  keep <- rownames(m)[rowMeans(m > 0) >= 0.10 & apply(m, 1, sd) > 0]
  if (!length(keep)) return(data.frame())
  map_dfr(keep, function(f) {
    v <- m[f, ]
    data.frame(feature = f, KW_P = kruskal.test(v ~ x$grp)$p.value, t(treat_anova(v, x$grp, x$blk)),
               t(setNames(tapply(v, x$grp, mean), paste0("Mean_", levels(x$grp)))),
               t(setNames(tapply(v, x$grp, sd),   paste0("SD_",   levels(x$grp)))), check.names = FALSE)
  }) %>% mutate(KW_FDR_BH = p.adjust(KW_P, "BH"), .after = KW_P) %>%
    mutate(ANOVA_FDR_BH = p.adjust(ANOVA_P, "BH"), .after = ANOVA_P) %>% arrange(KW_P)
}
dunn_table <- function(d) {         # d: measure, treatment, value
  bind_rows(lapply(split(d, d$measure, drop = TRUE), function(z)
    cbind(measure = as.character(z$measure[1]), as.data.frame(dunn_test(z, value ~ treatment, p.adjust.method = "BH"))[, -1])))
}

## Shared look: points have a shape for each block level
theme_16s <- function(base = 12) theme_bw(base_size = base) +
  theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95"),
        strip.text = element_text(face = "bold"), plot.title = element_text(face = "bold"), plot.subtitle = element_text(size = base * .8))
tilt <- theme(axis.text.x = element_text(angle = 45, hjust = 1, colour = "black"))
jitter_points <- function(x, size = 1.6) {
  if (is.null(x$blk)) list(geom_jitter(width = 0.15, height = 0, size = size))
  else list(geom_jitter(aes(shape = block), width = 0.15, height = 0, size = size), shape_scale(x))
}
shape_scale <- function(x) scale_shape_manual(values = rep_len(c(16, 17, 15, 18, 8, 3, 4, 7), nlevels(x$blk)), name = x$cfg$block)

ordination_plot <- function(x, xy, xlab, ylab, title, subtitle) {
  d <- data.frame(A1 = xy[, 1], A2 = xy[, 2], treatment = x$grp)
  if (!is.null(x$blk)) d$block <- x$blk
  big <- names(which(table(x$grp) >= 4))                                 # an ellipse needs >= 4 samples
  g <- ggplot(d, aes(A1, A2, colour = treatment)) +
    geom_hline(yintercept = 0, alpha = .25) + geom_vline(xintercept = 0, alpha = .25) +
    stat_ellipse(data = d[d$treatment %in% big, ], aes(fill = treatment), geom = "polygon", type = "t", level = 0.9,
                 alpha = 0.10, lty = 2, show.legend = FALSE) +
    (if (is.null(x$blk)) geom_point(size = 3) else geom_point(aes(shape = block), size = 3)) +
    scale_colour_manual(values = x$cols, name = x$cfg$group) + scale_fill_manual(values = x$cols) +
    labs(x = xlab, y = ylab, title = title, subtitle = subtitle) + theme_16s()
  if (is.null(x$blk)) g else g + shape_scale(x)
}

run_step <- function(s, x) {
  cat("\n--", s, "\n")
  f <- get0(paste0("step_", s), mode = "function")
  if (is.null(f)) stop("Unknown step: ", s)
  err <- path(x, paste0(s, "_ERROR.txt")); unlink(err)
  tryCatch(suppressWarnings(f(x)), error = function(e) {
    message("Step '", s, "' failed: ", conditionMessage(e)); writeLines(conditionMessage(e), err); x })
}

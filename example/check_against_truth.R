## Compare the pipeline results of the example with the known answer of the simulation.
## Rscript example/check_against_truth.R        (after run_analysis.R with config/analysis_example.R)
suppressPackageStartupMessages({ library(tidyverse); library(readxl) })
res <- "results/example/analysis"
truth <- read_tsv("example/truth_genus_relabund.tsv", show_col_types = FALSE) %>% pivot_longer(-1, names_to = "Genus", values_to = "true")
obs <- read_excel(file.path(res, "3_Taxonomy_Genus.xlsx"), sheet = "All_taxa_per_sample") %>% pivot_longer(-Genus, names_to = "sample-id", values_to = "observed")
d <- full_join(truth, obs, by = c("sample-id", "Genus")) %>% mutate(across(c(true, observed), ~ replace_na(.x, 0)))
r <- cor(d$true, d$observed)
g <- ggplot(d, aes(true, observed)) + geom_abline(lty = 2, colour = "grey50") + geom_point(alpha = .4, colour = "#0072B2", size = 1.5) +
  labs(x = "True abundance (%)", y = "Abundance found by the pipeline (%)", title = "Example data: found against true",
       subtitle = sprintf("%d genera x %d samples, Pearson r = %.3f", n_distinct(d$Genus), n_distinct(d$`sample-id`), r)) + theme_bw(12)
ggsave(file.path(res, "8_Found_vs_true.png"), g, width = 5.5, height = 5, dpi = 200)

eff <- read_tsv("example/truth_effects.tsv", show_col_types = FALSE)
ov <- read_excel(file.path(res, "5d_Differential_overview.xlsx"))
m <- intersect(c("LEfSe", "ANCOM-BC2", "MaAsLin2"), names(ov))
real <- eff$Genus[eff$log2FC_High_vs_Control != 0]
found <- c(lapply(setNames(m, m), function(k) ov$Genus[ov[[k]] %in% c(TRUE, "TRUE")]), list(`At least 2 methods` = ov$Genus[ov$Methods >= 2]))
tab <- imap_dfr(found, ~ tibble(Method = .y, Real_effects_found = sum(real %in% .x), of = length(real),
                                False_positives = length(setdiff(.x, real)), Which = paste(setdiff(.x, real), collapse = ", ")))
cat(sprintf("Correlation of found and true abundance: r = %.3f\n", r)); print(as.data.frame(tab))
write_tsv(tab, file.path(res, "8_Found_vs_true.tsv"))

## Install the R packages without conda, for example on Windows with RStudio.
## Tested versions: R 4.3 with Bioconductor 3.18 (see envs/r_16s.yml).
need <- function(p) p[!vapply(p, requireNamespace, logical(1), quietly = TRUE)]
cran <- need(c("tidyverse", "vegan", "ggpubr", "rstatix", "pheatmap", "openxlsx", "readxl", "ggrepel", "ape", "phangorn", "BiocManager", "remotes"))
if (length(cran)) install.packages(cran)
bioc <- need(c("dada2", "DECIPHER", "phyloseq", "biomformat", "decontam", "ANCOMBC", "Maaslin2"))
if (length(bioc)) BiocManager::install(bioc, update = FALSE)
# LEfSe: microbiomeMarker is no longer in Bioconductor (removed in release 3.21), so newer R needs GitHub
if (length(need("microbiomeMarker"))) {
  if (BiocManager::version() < "3.21") BiocManager::install("microbiomeMarker", update = FALSE)
  else remotes::install_github("yiluheihei/microbiomeMarker", upgrade = "never")
}
left <- need(c("dada2", "DECIPHER", "phyloseq", "biomformat", "decontam", "ANCOMBC", "Maaslin2", "microbiomeMarker"))
if (length(left)) message("Not installed: ", paste(left, collapse = ", "), ". Steps that use them will fail; the other steps still run.") else message("All packages are installed.")

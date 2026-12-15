# Run explicitly from the source directory. Package loading never installs dependencies.
cran <- c("shiny", "DT", "dplyr", "tidyr", "tibble", "ggplot2", "plotly", "readr", "stringr",
          "ggalluvial", "rlang", "MASS", "withr", "rrcov", "e1071", "Rtsne", "umap", "pkgload", "testthat")
missing <- cran[!vapply(cran, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) install.packages(missing, repos = "https://cloud.r-project.org")
# Optional local annotation and GSEA dependencies. Set TRUE before sourcing when needed.
if (isTRUE(getOption("OrganelleScopeR.install_bioc", FALSE))) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager", repos = "https://cloud.r-project.org")
  BiocManager::install(c("fgsea", "AnnotationDbi", "GO.db", "org.Mm.eg.db", "org.Hs.eg.db", "org.Rn.eg.db", "pRoloc"), ask = FALSE, update = FALSE)
}

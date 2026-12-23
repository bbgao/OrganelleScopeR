# =============================================================================
# File: R/example_data.R
# Project: OrganelleScopeR
# Version: 1.0.0
# Date: 2026-12-23
# Author: Benbo Gao <gaobenbo@gmail.com>
# Organization: Biomedical Research Center of Sir Run Run Shaw Hospital,
#   Zhejiang University School of Medicine, Hangzhou 310016
# Copyright (c) 2026 Benbo Gao. Licensed under the MIT License.
# Purpose: Load and simulate example organelle proteomics data.
# =============================================================================

load_example_data <- function() {
  folder <- system.file("extdata", package = "OrganelleScopeR")
  if (!nzchar(folder)) stop("Install OrganelleScopeR before loading the example.", call. = FALSE)
  x <- utils::read.csv(file.path(folder, "expression.csv"), row.names = 1, check.names = FALSE)
  pd <- utils::read.csv(file.path(folder, "sample_metadata.csv"), stringsAsFactors = FALSE)
  fd <- utils::read.csv(file.path(folder, "feature_metadata.csv"), stringsAsFactors = FALSE)
  out <- as_organelle_bundle(list(exprs_norm = as.matrix(x), pheno_df = pd, feature_df = fd,
                                 input_scale = "Synthetic log2-like intensities"))
  out$provenance$dataset <- "Synthetic demonstration; not experimental evidence"
  out
}

simulate_organelle_data <- function(n_proteins = 240, replicates = 3, seed = 1701) {
  if (n_proteins < 40 || replicates < 2 || n_proteins != as.integer(n_proteins) || replicates != as.integer(replicates))
    stop("Use at least 40 proteins and two replicate pairs.", call. = FALSE)
  withr::local_seed(seed)
  fractions <- c("1K", "3K", "6K", "12K", "24K", "80K")
  pd <- expand.grid(Fraction = fractions, Replicate = seq_len(replicates),
                    Treatments = c("Control", "Treatment"), stringsAsFactors = FALSE)
  pd$sampleid <- paste0(pd$Treatments, "_R", pd$Replicate, "_F", pd$Fraction)
  locs <- c("Mitochondrion", "ER", "Cytosol", "Nucleus")
  cls <- rep(seq_along(locs), length.out = n_proteins)
  centers <- rbind(c(0, .8, 2.4, 1.4, .3, 0), c(0, .2, .5, 1.5, 2.5, 1),
                   c(0, 0, .2, .3, 1, 2.5), c(2.5, 1.5, .5, .2, 0, 0))
  x <- centers[cls, match(pd$Fraction, fractions)] + matrix(stats::rnorm(n_proteins * nrow(pd), 0, .08), nrow = n_proteins) + 20
  moved <- seq_len(max(2, floor(n_proteins * .05)))
  x[moved, pd$Treatments == "Treatment" & pd$Fraction == "3K"] <- x[moved, pd$Treatments == "Treatment" & pd$Fraction == "3K"] + 1.6
  x[moved, pd$Treatments == "Treatment" & pd$Fraction == "6K"] <- x[moved, pd$Treatments == "Treatment" & pd$Fraction == "6K"] - 1.6
  rownames(x) <- sprintf("P%05d", seq_len(n_proteins)); colnames(x) <- pd$sampleid
  fd <- data.frame(UniqueID = rownames(x), Protein.ID = rownames(x), Gene.Name = sprintf("SYN%05d", seq_len(n_proteins)),
                   final_location = locs[cls], final_source = "Synthetic marker")
  as_organelle_bundle(list(exprs_norm = x, pheno_df = pd, feature_df = fd, input_scale = "Synthetic log2-like intensities"))
}

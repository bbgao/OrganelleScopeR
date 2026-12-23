# =============================================================================
# File: tests/testthat/test-contracts.R
# Project: OrganelleScopeR
# Version: 1.0.0
# Date: 2026-12-23
# Author: Benbo Gao <gaobenbo@gmail.com>
# Organization: Biomedical Research Center of Sir Run Run Shaw Hospital,
#   Zhejiang University School of Medicine, Hangzhou 310016
# Copyright (c) 2026 Benbo Gao. Licensed under the MIT License.
# Purpose: Test data contracts and input alignment.
# =============================================================================

test_that("prepared metadata are aligned by keys, not row position", {
  b <- load_example_data()
  b$pheno_df <- b$pheno_df[rev(seq_len(nrow(b$pheno_df))), ]
  b$feature_df <- b$feature_df[rev(seq_len(nrow(b$feature_df))), ]
  z <- as_organelle_bundle(b)
  expect_identical(z$pheno_df$sampleid, colnames(z$exprs_norm))
  expect_identical(z$feature_df$UniqueID, rownames(z$exprs_norm))
})
test_that("missing or duplicate identifiers fail explicitly", {
  b <- load_example_data(); b$pheno_df$sampleid[2] <- b$pheno_df$sampleid[1]
  expect_error(as_organelle_bundle(b), "unique")
  b <- load_example_data(); b$feature_df <- b$feature_df[-1, ]
  expect_error(as_organelle_bundle(b), "Missing UniqueID")
})
test_that("missing values are preserved and text assays rejected", {
  b <- load_example_data(); b$exprs_norm[1, 1] <- NA_real_
  expect_true(is.na(as_organelle_bundle(b)$exprs_norm[1, 1]))
  expect_true(is.na(row_zscore_matrix(b$exprs_norm)[1, 1]))
  b$exprs_norm <- matrix("bad", 2, 2)
  expect_error(as_organelle_bundle(b), "numeric")
})
test_that("broad ER substring does not mislabel peroxisomes or extracellular space", {
  expect_identical(standardize_location(c("peroxisome", "extracellular", "ER", "plasma membrane")),
    c("Peroxisome", "Extracellular", "ER", "Plasma_membrane"))
})
test_that("raw import aligns shuffled protein keys and preserves values", {
  b <- load_example_data(); dw <- as.data.frame(b$exprs_norm)
  dw$UniqueID <- rownames(dw); dw <- dw[rev(seq_len(nrow(dw))), ]
  z <- as_organelle_bundle(list(data_results = b$feature_df, data_wide = dw, MetaData = b$pheno_df))
  expect_equal(z$exprs_norm, b$exprs_norm)
})
test_that("ambiguous sample names are never assigned invented design values", {
  dw <- data.frame(x = 1:3, y = 2:4)
  expect_error(OrganelleScopeR:::infer_metadata_from_data_wide(dw), "Provide MetaData")
})
test_that("metadata selectors cannot fall back to identifiers", {
  d <- data.frame(UniqueID = c("a", "b"), Confidence = c(.8, .9))
  expect_length(OrganelleScopeR:::feature_categorical_columns(d), 0)
})
test_that("fraction average order and arbitrary labels remain identifiable", {
  b <- load_example_data()
  a <- make_condition_average(b$exprs_norm, b$pheno_df)
  expect_identical(colnames(a$Control), paste0("F", c("1K", "3K", "6K", "12K", "24K", "80K")))
  expect_equal(a$Control[, "F3K"], rowMeans(b$exprs_norm[, grepl("^Control_.*_F3K$", colnames(b$exprs_norm)), drop = FALSE]))
})
test_that("fraction-pair score matches an independent four-mean calculation", {
  b <- load_example_data(); z <- compute_fraction_shift(b$exprs_norm, b$pheno_df, b$feature_df)
  x <- b$exprs_norm["P00001", ]; pd <- b$pheno_df
  avg <- function(c, f) mean(x[pd$Treatments == c & pd$Fraction == f])
  expected <- (avg("Treatment", "3K")-avg("Treatment", "6K"))-(avg("Control", "3K")-avg("Control", "6K"))
  expect_equal(z$protein_scores$Delta_shift[z$protein_scores$UniqueID == "P00001"], expected)
  expect_error(compute_fraction_shift(b$exprs_norm,b$pheno_df,b$feature_df,fraction_a="absent"), "Both selected")
})
test_that("peak ties are unassigned and overlapping components do not duplicate protein scores", {
  b <- load_example_data(); b$exprs_norm[1, ] <- 1
  m <- data.frame(gene = rep(b$feature_df$Gene.Name[1], 2), component = c("A", "B"))
  z <- compute_fraction_shift(b$exprs_norm,b$pheno_df,b$feature_df,marker_table=m)
  expect_equal(nrow(z$protein_scores), 1)
  expect_equal(nrow(z$shift_score), 2)
  expect_true(is.na(z$protein_scores$Control_peak))
})
test_that("ORA uses the declared measured universe and retains zero-overlap sets", {
  t2g <- data.frame(term = rep(c("A", "B"), each = 3), gene = c("g1","g2","g3","g4","g5","g6"))
  z <- OrganelleScopeR:::run_ora_term2gene(c("g1","g2"), paste0("g",1:10), t2g, min_gs_size=1)
  expected <- phyper(1, 3, 7, 2, lower.tail=FALSE)
  expect_equal(z$pvalue[z$ID=="A"], expected)
  expect_equal(z$p.adjust[z$ID=="A"], min(1, expected*2))
  expect_equal(z$pvalue[z$ID=="B"], 1)
})
test_that("reproducibility is not converted into signed biological direction", {
  d <- data.frame(Gene.Name=c("a","b"),Combined_P=c(.01,.01),FDR=c(.02,.02),M_score=c(2,2),R_score=c(-.5,.5),Hit=c(FALSE,TRUE))
  z <- OrganelleScopeR:::prepare_mr_table_for_enrichment(d)
  expect_equal(z$rank_score, c(0,1))
})
test_that("file type detection uses original upload name", {
  f <- tempfile(); write.csv(data.frame(term="t",gene="g"), f, row.names=FALSE)
  expect_equal(load_term2gene_file(f, "genes.csv")$gene, "g")
})
test_that("analysis export preserves identifiers and records the software version", {
  f <- tempfile(fileext=".rds"); b <- load_example_data()
  export_analysis_bundle(b,f,settings=list(example=TRUE)); z <- readRDS(f)
  expect_identical(z$version,"1.0.0")
  expect_equal(z$exprs_norm,b$exprs_norm)
  expect_true(z$settings$example)
})

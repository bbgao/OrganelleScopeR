# =============================================================================
# File: tests/testthat/test-analysis.R
# Project: OrganelleScopeR
# Version: 1.0.0
# Date: 2026-12-23
# Author: Benbo Gao <gaobenbo@gmail.com>
# Organization: Biomedical Research Center of Sir Run Run Shaw Hospital,
#   Zhejiang University School of Medicine, Hangzhou 310016
# Copyright (c) 2026 Benbo Gao. Licensed under the MIT License.
# Purpose: Test analysis functions.
# =============================================================================

test_that("MR rejects duplicate design cells", {
  skip_if_not_installed("rrcov")
  b <- load_example_data(); b$pheno_df$Fraction[2] <- b$pheno_df$Fraction[1]
  expect_error(run_MR_analysis(b$exprs_norm,b$pheno_df,b$feature_df), "Duplicate condition")
})
test_that("MR results are invariant to sample column order and restore RNG", {
  skip_if_not_installed("rrcov")
  b <- load_example_data(); set.seed(4); old <- .Random.seed
  a <- run_MR_analysis(b$exprs_norm,b$pheno_df,b$feature_df)
  expect_identical(.Random.seed,old)
  z <- run_MR_analysis(b$exprs_norm[,rev(seq_len(ncol(b$exprs_norm)))],b$pheno_df,b$feature_df)
  expect_equal(a$FDR[match(z$UniqueID,a$UniqueID)],z$FDR,tolerance=1e-8)
  expect_true(all(is.finite(a$M_score)))
  expect_true(all(attr(a,"diagnostics")$Rank==5))
})
test_that("mean-centered MR is invariant to a uniform condition offset on the supplied scale", {
  skip_if_not_installed("rrcov")
  b <- load_example_data(); a <- run_MR_analysis(b$exprs_norm,b$pheno_df,b$feature_df)
  b$exprs_norm[,b$pheno_df$Treatments=="Treatment"] <- b$exprs_norm[,b$pheno_df$Treatments=="Treatment"]+5
  z <- run_MR_analysis(b$exprs_norm,b$pheno_df,b$feature_df)
  expect_equal(a$FDR[match(z$UniqueID,a$UniqueID)],z$FDR,tolerance=1e-6)
})
test_that("MR missing profiles are not zero-imputed", {
  skip_if_not_installed("rrcov")
  b <- load_example_data(); b$exprs_norm[1,] <- NA_real_
  a <- run_MR_analysis(b$exprs_norm,b$pheno_df,b$feature_df)
  expect_true(is.na(a$FDR[a$UniqueID=="P00001"]))
  expect_false(a$Hit[a$UniqueID=="P00001"])
})
test_that("transition comparison aligns shared fractions", {
  b <- load_example_data()
  z <- make_transition_results(b$exprs_norm,b$pheno_df,b$feature_df)
  j <- rev(seq_len(ncol(b$exprs_norm)))
  a <- make_transition_results(b$exprs_norm[,j],b$pheno_df,b$feature_df,control_label="Control",treated_label="Treatment")
  expect_equal(z$transition_df$Treatment,a$transition_df$Treatment)
  expect_equal(colnames(z$ctrl_mat),colnames(z$treat_mat))
})
test_that("LDA fails clearly with only two classes", {
  b <- load_example_data()
  expect_error(run_dimred(b$exprs_norm,method="LDA",groups=rep(c("A","B"),120)),"at least three")
})
test_that("PCA removes constant columns and reports median filling", {
  b <- load_example_data(); x <- b$exprs_norm; x[,1] <- 0; x[1,2] <- NA
  z <- run_dimred(x)
  expect_equal(z$diagnostics$dropped_columns,1)
  expect_equal(z$diagnostics$median_filled_values,1)
  expect_equal(nrow(z$coords),240)
})
test_that("SVM aligns shuffled feature metadata by ID", {
  skip_if_not_installed("e1071")
  b <- load_example_data()
  a <- run_svm_classification(b$exprs_norm,b$feature_df,organelle_col="final_location")
  z <- run_svm_classification(b$exprs_norm,b$feature_df[240:1,],organelle_col="final_location")
  expect_identical(a$feature_df$SVM_location,z$feature_df$SVM_location)
  expect_equal(a$feature_df$SVM_confidence,z$feature_df$SVM_confidence)
})

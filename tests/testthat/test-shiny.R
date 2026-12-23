# =============================================================================
# File: tests/testthat/test-shiny.R
# Project: OrganelleScopeR
# Version: 1.0.0
# Date: 2026-12-23
# Author: Benbo Gao <gaobenbo@gmail.com>
# Organization: Biomedical Research Center of Sir Run Run Shaw Hospital,
#   Zhejiang University School of Medicine, Hangzhou 310016
# Copyright (c) 2026 Benbo Gao. Licensed under the MIT License.
# Purpose: Test Shiny application construction.
# =============================================================================

test_that("the application constructs all primary tabs", {
  ui <- OrganelleScopeR:::app_ui()
  html <- as.character(ui)
  expect_true(any(grepl("OrganelleScopeR",html,fixed=TRUE)))
  expect_true(any(grepl("Fraction Shift",html,fixed=TRUE)))
})
test_that("loading the synthetic dataset clears all prior analysis state", {
  rv <- shiny::reactiveValues(data=NULL,mr_result=data.frame(stale=1),transition_cache=list(stale=TRUE),settings=list(stale=TRUE))
  shiny::testServer(OrganelleScopeR:::mod_data_upload_server, args=list(rv=rv), {
    session$setInputs(demo=1)
    expect_equal(nrow(rv$data$exprs_norm),240)
    expect_null(rv$mr_result)
    expect_null(rv$transition_cache)
    expect_null(rv$settings)
  })
})

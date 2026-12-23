# =============================================================================
# File: R/utils_packages.R
# Project: OrganelleScopeR
# Version: 1.0.0
# Date: 2026-12-23
# Author: Benbo Gao <gaobenbo@gmail.com>
# Organization: Biomedical Research Center of Sir Run Run Shaw Hospital,
#   Zhejiang University School of Medicine, Hangzhou 310016
# Copyright (c) 2026 Benbo Gao. Licensed under the MIT License.
# Purpose: Shared package utility functions.
# =============================================================================

`%||%` <- function(x, y) {
  if (is.null(x) || length(x) == 0) y else x
}

check_packages <- function(packages, stop_on_missing = FALSE) {
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) > 0 && isTRUE(stop_on_missing)) {
    stop(
      "Missing required packages: ", paste(missing, collapse = ", "),
      ". Install them before running this function.",
      call. = FALSE
    )
  }
  invisible(missing)
}

safe_filename <- function(x) {
  x <- base::gsub("[^A-Za-z0-9._-]+", "_", as.character(x))
  x <- base::gsub("_+", "_", x)
  x <- base::gsub("^_|_$", "", x)
  ifelse(base::nchar(x) == 0, "file", x)
}

safe_choice <- function(x, default = NULL) {
  x <- unique(as.character(x))
  x <- x[!is.na(x) & x != ""]
  if (length(x) == 0) default else x
}

notify_error <- function(e) {
  shiny::showNotification(conditionMessage(e), type = "error", duration = 8)
}


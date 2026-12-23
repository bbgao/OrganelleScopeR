# =============================================================================
# File: R/validation.R
# Project: OrganelleScopeR
# Version: 1.0.0
# Date: 2026-12-23
# Author: Benbo Gao <gaobenbo@gmail.com>
# Organization: Biomedical Research Center of Sir Run Run Shaw Hospital,
#   Zhejiang University School of Medicine, Hangzhou 310016
# Copyright (c) 2026 Benbo Gao. Licensed under the MIT License.
# Purpose: Input validation helpers.
# =============================================================================

validate_ids <- function(ids, label) {
  if (is.null(ids) || !length(ids) || anyNA(ids) || any(!nzchar(as.character(ids))) || anyDuplicated(ids))
    stop(label, " must be present, nonempty and unique.", call. = FALSE)
  invisible(TRUE)
}

align_metadata <- function(df, ids, key) {
  df <- as.data.frame(df, stringsAsFactors = FALSE)
  keys <- if (key %in% names(df)) as.character(df[[key]]) else rownames(df)
  validate_ids(keys, paste(key, "metadata IDs"))
  idx <- match(ids, keys)
  if (anyNA(idx)) stop("Missing ", key, " metadata for: ", paste(head(ids[is.na(idx)], 5), collapse = ", "), call. = FALSE)
  df <- df[idx, , drop = FALSE]
  df[[key]] <- ids; rownames(df) <- ids
  df
}

validate_design <- function(exprs_mat, pheno_df, treatment_col, fraction_col,
                            replicate_col = NULL, control_label = NULL, treated_label = NULL) {
  if (!is.matrix(exprs_mat) || !is.numeric(exprs_mat)) stop("A numeric expression matrix is required.", call. = FALSE)
  validate_ids(rownames(exprs_mat), "Protein IDs"); validate_ids(colnames(exprs_mat), "Sample IDs")
  pd <- align_metadata(pheno_df, colnames(exprs_mat), "sampleid")
  cols <- c(treatment_col, fraction_col, replicate_col)
  if (!all(cols %in% names(pd))) stop("Missing design columns: ", paste(setdiff(cols, names(pd)), collapse = ", "), call. = FALSE)
  if (any(vapply(pd[cols], function(x) anyNA(x) || any(!nzchar(trimws(as.character(x)))), logical(1))))
    stop("Design columns cannot contain missing or empty values.", call. = FALSE)
  if (!is.null(control_label) && !is.null(treated_label)) {
    if (identical(control_label, treated_label)) stop("Control and treatment must differ.", call. = FALSE)
    if (!all(c(control_label, treated_label) %in% pd[[treatment_col]])) stop("Condition label not found.", call. = FALSE)
  }
  if (!is.null(replicate_col)) {
    selected <- if (is.null(control_label)) rep(TRUE, nrow(pd)) else pd[[treatment_col]] %in% c(control_label, treated_label)
    if (anyDuplicated(pd[selected, cols, drop = FALSE]))
      stop("Duplicate condition/replicate/fraction rows: aggregate technical replicates explicitly before analysis.", call. = FALSE)
  }
  pd
}

clear_analysis <- function(rv) {
  for (nm in c("mr_result", "mr_cache", "transition_df", "transition_cache", "merged_df",
               "organelle_summary", "mito_shift", "enrichment", "enrichment_cache", "settings")) rv[[nm]] <- NULL
}

record_settings <- function(rv, module, settings) {
  old <- shiny::isolate(rv$settings) %||% list()
  old[[module]] <- settings
  rv$settings <- old
}

export_analysis_bundle <- function(bundle, file, results = list(), settings = list()) {
  if (!is.list(results) || !is.list(settings)) stop("results and settings must be lists.", call. = FALSE)
  validated <- as_prepared_organelle_bundle(bundle)
  out <- list(exprs_norm = validated$exprs_norm, pheno_df = validated$pheno_df,
              feature_df = validated$feature_df, results = results, settings = settings,
              provenance = bundle$provenance, software = "OrganelleScopeR", version = "1.0.0",
              session_info = utils::sessionInfo())
  saveRDS(out, file)
  invisible(normalizePath(file, mustWork = TRUE))
}

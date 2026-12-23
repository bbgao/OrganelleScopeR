# =============================================================================
# File: R/utils_ui_helpers.R
# Project: OrganelleScopeR
# Version: 1.0.0
# Date: 2026-12-23
# Author: Benbo Gao <gaobenbo@gmail.com>
# Organization: Biomedical Research Center of Sir Run Run Shaw Hospital,
#   Zhejiang University School of Medicine, Hangzhou 310016
# Copyright (c) 2026 Benbo Gao. Licensed under the MIT License.
# Purpose: Shared Shiny interface helpers.
# =============================================================================

is_numeric_like_column <- function(x) {
  if (is.numeric(x) || is.integer(x)) {
    return(TRUE)
  }

  # Treat character columns that are almost entirely numeric as numeric selector columns.
  x_chr <- as.character(x)
  x_chr <- x_chr[!is.na(x_chr) & x_chr != ""]
  if (length(x_chr) == 0) {
    return(FALSE)
  }

  x_num <- suppressWarnings(as.numeric(x_chr))
  mean(is.finite(x_num)) >= 0.95
}

feature_categorical_columns <- function(feature_df,
                                        exclude_identity = TRUE,
                                        exclude_numeric = TRUE) {
  cols <- colnames(feature_df)

  exclude_cols <- character(0)
  if (isTRUE(exclude_identity)) {
    exclude_cols <- c(exclude_cols, "UniqueID", "Protein.ID", "Gene.Name")
  }

  # Confidence columns should not be used as localization/source/color selectors.
  exclude_cols <- c(exclude_cols, "Confidence", "SVM_confidence")

  keep <- cols[!cols %in% exclude_cols]

  if (isTRUE(exclude_numeric)) {
    keep <- keep[!vapply(feature_df[keep], is_numeric_like_column, logical(1))]
  }

  keep <- keep[!is.na(keep) & keep != ""]



  keep
}

safe_selected_col <- function(preferred, choices) {
  preferred <- preferred[!is.na(preferred) & preferred != ""]
  hit <- preferred[preferred %in% choices]
  if (length(hit) > 0) {
    hit[1]
  } else if (length(choices) > 0) {
    choices[1]
  } else {
    NULL
  }
}

parse_marker_text <- function(x) {
  if (is.null(x) || length(x) == 0) {
    return(character(0))
  }

  x <- paste(x, collapse = "\n")

  # Convert escaped newline text into real newlines
  x <- base::gsub("\\\\r\\\\n|\\\\n|\\\\r", "\n", x, perl = TRUE)

  # Split by comma, semicolon, or any real whitespace
  # Do NOT use \\n or \\t inside the split regex.
  parts <- base::unlist(
    base::strsplit(x, "[,;[:space:]]+", perl = TRUE),
    use.names = FALSE
  )

  parts <- base::trimws(parts)
  parts <- parts[!base::is.na(parts) & parts != ""]

  base::unique(parts)
}

make_transition_label <- function(x) {
  x <- as.character(x)
  x <- sub("^(Control|Treatment|Sham|TAC):\\s*", "", x)
  x
}


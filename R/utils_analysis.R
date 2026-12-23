# =============================================================================
# File: R/utils_analysis.R
# Project: OrganelleScopeR
# Version: 1.0.0
# Date: 2026-12-23
# Author: Benbo Gao <gaobenbo@gmail.com>
# Organization: Biomedical Research Center of Sir Run Run Shaw Hospital,
#   Zhejiang University School of Medicine, Hangzhou 310016
# Copyright (c) 2026 Benbo Gao. Licensed under the MIT License.
# Purpose: Analysis functions for localization and protein redistribution.
# =============================================================================

standardize_location <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- "Unknown"
  x <- trimws(x)
  x <- gsub("_", " ", x)
  x_lower <- tolower(x)
  x_lower[x_lower %in% c("", "unknown", "unassigned", "na", "none")] <- "unknown"

  dplyr::case_when(
    grepl("mitochond", x_lower) ~ "Mitochondrion",
    grepl("nucleus|nuclear", x_lower) ~ "Nucleus",
    grepl("golgi", x_lower) ~ "Golgi",
    grepl("\\ber\\b|endoplasmic reticulum", x_lower) ~ "ER",
    grepl("plasma membrane|cell membrane", x_lower) ~ "Plasma_membrane",
    grepl("cytosol|cytoplasm", x_lower) ~ "Cytosol",
    grepl("lysosome", x_lower) ~ "Lysosome",
    grepl("endosome", x_lower) ~ "Endosome",
    grepl("peroxisome", x_lower) ~ "Peroxisome",
    grepl("ribosome", x_lower) ~ "Ribosome",
    grepl("proteasome", x_lower) ~ "Proteasome",
    grepl("cytoskeleton|actin|microtubule|intermediate filament", x_lower) ~ "Cytoskeleton",
    grepl("extracellular|secreted", x_lower) ~ "Extracellular",
    x_lower == "unknown" ~ "Unknown",
    TRUE ~ stringr::str_to_title(x_lower)
  )
}

make_condition_average <- function(exprs_mat, pheno_df,
                                   treatment_col = "Treatments", fraction_col = "Fraction") {
  pd <- validate_design(exprs_mat, pheno_df, treatment_col, fraction_col)
  out <- list()
  for (trt in unique(as.character(pd[[treatment_col]]))) {
    p <- pd[as.character(pd[[treatment_col]]) == trt, , drop = FALSE]
    fractions <- levels(droplevels(make_ordered_fraction_factor(p[[fraction_col]])))
    mat <- vapply(fractions, function(fr) {
      ids <- rownames(p)[as.character(p[[fraction_col]]) == fr]
      rowMeans(exprs_mat[, ids, drop = FALSE], na.rm = TRUE)
    }, numeric(nrow(exprs_mat)))
    dim(mat) <- c(nrow(exprs_mat), length(fractions))
    dimnames(mat) <- list(rownames(exprs_mat), paste0("F", fractions))
    mat[!is.finite(mat)] <- NA_real_
    out[[trt]] <- mat
  }
  out
}

run_dimred <- function(mat, method = "PCA", dims = c(1, 2), methargs = list(), groups = NULL, seed = 1701) {
  method <- toupper(method); withr::local_seed(seed)
  mat <- as.matrix(mat)
  if (!is.numeric(mat) || nrow(mat) < 3 || length(dims) != 2 || any(dims < 1) || any(dims != as.integer(dims)))
    stop("Dimensional reduction requires a numeric matrix with at least three rows and two valid dimensions.", call. = FALSE)
  mat[!is.finite(mat)] <- NA_real_
  if (any(rowSums(!is.na(mat)) == 0)) stop("Remove entirely missing protein profiles before mapping.", call. = FALSE)
  keep <- vapply(seq_len(ncol(mat)), function(j) { s <- stats::sd(mat[, j], na.rm = TRUE); is.finite(s) && s > 0 }, logical(1))
  mat <- mat[, keep, drop = FALSE]
  if (ncol(mat) < max(dims)) stop("Too few variable columns for the requested dimensions.", call. = FALSE)
  missing_count <- sum(is.na(mat))
  for (j in seq_len(ncol(mat))) mat[is.na(mat[, j]), j] <- stats::median(mat[, j], na.rm = TRUE)
  if (method == "PCA") {
    fit <- do.call(stats::prcomp, utils::modifyList(list(x = mat, scale. = TRUE, center = TRUE), methargs))
    if (max(dims) > ncol(fit$x)) stop("Requested PCA dimensions are unavailable.", call. = FALSE)
    coords <- fit$x[, dims, drop = FALSE]
    pct <- 100 * fit$sdev^2 / sum(fit$sdev^2)
    labs <- paste0("PC", dims, " (", round(pct[dims], 1), "%)")
  } else if (method == "MDS") {
    if (max(dims) >= nrow(mat)) stop("Too few rows for MDS dimensions.", call. = FALSE)
    coords <- stats::cmdscale(stats::dist(mat), k = max(dims))[, dims, drop = FALSE]
    labs <- paste0("MDS", dims)
  } else if (method %in% c("T-SNE", "TSNE")) {
    check_packages("Rtsne", TRUE)
    args <- utils::modifyList(list(X = mat, dims = max(dims), perplexity = min(30, floor((nrow(mat) - 2) / 3)), check_duplicates = FALSE), methargs)
    if (args$perplexity < 1 || 3 * args$perplexity >= nrow(mat) - 1) stop("t-SNE perplexity is too large for this dataset.", call. = FALSE)
    fit <- do.call(Rtsne::Rtsne, args); coords <- fit$Y[, dims, drop = FALSE]; labs <- paste0("tSNE", dims)
  } else if (method == "UMAP") {
    check_packages("umap", TRUE)
    fit <- do.call(umap::umap, c(list(d = mat), utils::modifyList(list(n_neighbors = min(15, nrow(mat) - 1), min_dist = 0.1, metric = "euclidean"), methargs)))
    if (max(dims) > ncol(fit$layout)) stop("Requested UMAP dimensions are unavailable.", call. = FALSE)
    coords <- fit$layout[, dims, drop = FALSE]; labs <- paste0("UMAP", dims)
  } else if (method == "LDA") {
    if (length(groups) != nrow(mat) || anyNA(groups)) stop("LDA requires one nonmissing label per row.", call. = FALSE)
    groups <- droplevels(factor(groups))
    if (nlevels(groups) <= max(dims) || any(table(groups) < 2)) stop("A two-dimensional LDA requires at least three classes with two proteins each.", call. = FALSE)
    fit <- do.call(MASS::lda, utils::modifyList(list(x = mat, grouping = groups), methargs))
    coords <- stats::predict(fit, mat)$x[, dims, drop = FALSE]; labs <- paste0("LD", dims)
  } else stop("Unsupported dimensional reduction: ", method, call. = FALSE)
  coords <- as.data.frame(coords); names(coords) <- c("Dim1", "Dim2"); rownames(coords) <- rownames(mat)
  list(coords = coords, xlab = labs[1], ylab = labs[2], method = method,
       diagnostics = list(median_filled_values = missing_count, dropped_columns = sum(!keep), seed = seed))
}

safe_cor <- function(x, y, min_n = 3) {
  x <- as.numeric(x)
  y <- as.numeric(y)

  keep <- is.finite(x) & is.finite(y)
  x <- x[keep]
  y <- y[keep]

  if (length(x) < min_n || length(y) < min_n) {
    return(NA_real_)
  }

  if (stats::sd(x, na.rm = TRUE) == 0 || stats::sd(y, na.rm = TRUE) == 0) {
    return(NA_real_)
  }

  stats::cor(x, y, use = "pairwise.complete.obs")
}

run_MR_analysis <- function(exprs_mat, pheno_df, feature_df = NULL,
                            label_cols = c("Protein.ID", "Gene.Name"),
                            treatment_col = "Treatments", replicate_col = "Replicate",
                            fraction_col = "Fraction", control_label = "Control", treated_label = "Treatment",
                            movement_cutoff = -log10(0.05), reproducibility_cutoff = 0.6,
                            min_fraction_prop = 0.6, min_shared_fractions = 3,
                            min_significant_replicates = 2, center_profiles = TRUE, seed = 1701) {
  check_packages("rrcov", stop_on_missing = TRUE)
  if (!is.finite(movement_cutoff) || movement_cutoff < 0 || !is.finite(reproducibility_cutoff) ||
      abs(reproducibility_cutoff) > 1 || min_significant_replicates < 2 ||
      min_shared_fractions < 3 || min_fraction_prop <= 0 || min_fraction_prop > 1)
    stop("Invalid MR thresholds.", call. = FALSE)
  pd <- validate_design(exprs_mat, pheno_df, treatment_col, fraction_col,
                        replicate_col, control_label, treated_label)
  reps <- intersect(as.character(pd[pd[[treatment_col]] == control_label, replicate_col]),
                    as.character(pd[pd[[treatment_col]] == treated_label, replicate_col]))
  reps <- sort(unique(reps))
  if (length(reps) < 2) stop("MR requires at least two explicitly matched replicate IDs across conditions.", call. = FALSE)
  withr::local_seed(seed)
  delta_list <- pval_list <- list(); diagnostics <- list()
  for (rep_id in reps) {
    ctrl <- pd[pd[[treatment_col]] == control_label & as.character(pd[[replicate_col]]) == rep_id, , drop = FALSE]
    trt <- pd[pd[[treatment_col]] == treated_label & as.character(pd[[replicate_col]]) == rep_id, , drop = FALSE]
    shared <- intersect(as.character(ctrl[[fraction_col]]), as.character(trt[[fraction_col]]))
    shared <- levels(make_ordered_fraction_factor(shared))
    prop <- length(shared) / length(union(ctrl[[fraction_col]], trt[[fraction_col]]))
    if (length(shared) < min_shared_fractions || prop < min_fraction_prop) {
      diagnostics[[rep_id]] <- data.frame(Replicate = rep_id, Fractions = length(shared),
         Complete_proteins = 0L, Rank = NA_integer_, Status = "Insufficient shared fractions")
      next
    }
    cmat <- exprs_mat[, rownames(ctrl)[match(shared, as.character(ctrl[[fraction_col]]))], drop = FALSE]
    tmat <- exprs_mat[, rownames(trt)[match(shared, as.character(trt[[fraction_col]]))], drop = FALSE]
    delta <- tmat - cmat
    # Removing the within-profile mean isolates shape changes from an additive abundance shift.
    if (isTRUE(center_profiles)) delta <- delta - rowMeans(delta)
    colnames(delta) <- shared
    good <- apply(delta, 1, function(x) all(is.finite(x)))
    d <- delta[good, , drop = FALSE]
    if (nrow(d) < 10) stop("Too few complete protein profiles in replicate ", rep_id, ".", call. = FALSE)
    # Mean-centered and compositional profiles are rank deficient; fit only their nonzero subspace.
    basis <- stats::prcomp(d, center = TRUE, scale. = FALSE)
    rank <- sum(basis$sdev > max(basis$sdev) * 1e-8)
    if (rank < 1 || nrow(d) <= 2 * rank + 1)
      stop("Insufficient independent protein profiles for robust covariance in replicate ", rep_id, ".", call. = FALSE)
    scores <- basis$x[, seq_len(rank), drop = FALSE]
    fit <- tryCatch(rrcov::CovMcd(scores), error = function(e)
      stop("Robust covariance failed for replicate ", rep_id, ": ", conditionMessage(e), call. = FALSE))
    md <- stats::mahalanobis(scores, center = rrcov::getCenter(fit), cov = rrcov::getCov(fit))
    pv <- rep(NA_real_, nrow(exprs_mat))
    pv[good] <- pmax(stats::pchisq(md, df = rank, lower.tail = FALSE), .Machine$double.xmin)
    delta_list[[rep_id]] <- delta; pval_list[[rep_id]] <- pv
    diagnostics[[rep_id]] <- data.frame(Replicate = rep_id, Fractions = length(shared),
       Complete_proteins = sum(good), Rank = rank, Status = "Included")
  }
  if (length(delta_list) < min_significant_replicates) stop("Too few valid replicate pairs after filtering.", call. = FALSE)
  pmat <- do.call(cbind, pval_list)
  nvalid <- rowSums(is.finite(pmat))
  combined <- apply(pmat, 1, function(p) {
    p <- p[is.finite(p)]
    if (length(p) < min_significant_replicates) return(NA_real_)
    stats::pchisq(-2 * sum(log(p)), df = 2 * length(p), lower.tail = FALSE)
  })
  combined[is.finite(combined)] <- pmax(combined[is.finite(combined)], .Machine$double.xmin)
  fdr <- stats::p.adjust(combined, "BH")
  m <- -log10(fdr)
  r <- vapply(seq_len(nrow(exprs_mat)), function(i) {
    pairs <- utils::combn(seq_along(delta_list), 2, simplify = FALSE)
    cors <- vapply(pairs, function(j) {
      a <- delta_list[[j[1]]]; b <- delta_list[[j[2]]]
      common <- intersect(colnames(a), colnames(b))
      safe_cor(a[i, common], b[i, common])
    }, numeric(1))
    cors <- cors[is.finite(cors)]
    if (length(cors)) stats::median(cors) else NA_real_
  }, numeric(1))
  out <- data.frame(UniqueID = rownames(exprs_mat), Combined_P = combined, FDR = fdr,
     M_score = m, R_score = r, Significant_replicates = rowSums(pmat < 0.05, na.rm = TRUE),
     Valid_replicates = nvalid)
  out <- classify_mr_hits(out, movement_cutoff, reproducibility_cutoff, min_significant_replicates)
  if (!is.null(feature_df)) {
    fd <- align_metadata(feature_df, rownames(exprs_mat), "UniqueID")
    out <- dplyr::left_join(out, fd[, intersect(c("UniqueID", label_cols), names(fd)), drop = FALSE], by = "UniqueID")
  }
  out <- out[order(-out$M_score, -out$R_score, na.last = TRUE), , drop = FALSE]
  attr(out, "diagnostics") <- do.call(rbind, diagnostics)
  attr(out, "settings") <- list(control = control_label, treatment = treated_label,
    treatment_col = treatment_col, fraction_col = fraction_col, replicate_col = replicate_col,
    movement_cutoff = movement_cutoff, reproducibility_cutoff = reproducibility_cutoff,
    min_significant_replicates = min_significant_replicates, center_profiles = center_profiles,
    min_fraction_prop = min_fraction_prop, min_shared_fractions = min_shared_fractions, seed = seed,
    inference = "Approximate robust outlier screen; independent replicate pairs assumed")
  out
}

build_marker_centroids <- function(mat,
                                   feature_df,
                                   organelle_col = "final_location",
                                   protein_id_col = "UniqueID") {
  if (!protein_id_col %in% colnames(feature_df)) {
    feature_df[[protein_id_col]] <- rownames(feature_df)
  }

  feature_use <- feature_df |>
    dplyr::filter(
      !is.na(.data[[organelle_col]]),
      !.data[[organelle_col]] %in% c("Unknown", "Unassigned"),
      .data[[protein_id_col]] %in% rownames(mat)
    )

  organelles <- sort(unique(feature_use[[organelle_col]]))
  centroids <- sapply(organelles, function(org) {
    proteins <- feature_use |>
      dplyr::filter(.data[[organelle_col]] == org) |>
      dplyr::pull(dplyr::all_of(protein_id_col)) |>
      intersect(rownames(mat))
    colMeans(mat[proteins, , drop = FALSE], na.rm = TRUE)
  })

  t(centroids)
}

assign_organelle <- function(protein_profile, marker_profiles) {
  cors <- apply(marker_profiles, 1, function(x) safe_cor(protein_profile, x, min_n = 3))
  good <- cors[is.finite(cors)]
  if (!length(good) || max(good) <= 0 || sum(abs(good - max(good)) < 1e-10) != 1) return("Unknown")
  names(good)[which.max(good)]
}

predict_locations <- function(mat, centroids) {
  preds <- vapply(seq_len(nrow(mat)), function(i) {
    assign_organelle(mat[i, ], centroids)
  }, character(1))
  data.frame(UniqueID = rownames(mat), Location = preds, stringsAsFactors = FALSE)
}

make_transition_results <- function(exprs_mat,
                                    pheno_df,
                                    feature_df,
                                    mr_result = NULL,
                                    treatment_col = "Treatments",
                                    fraction_col = "Fraction",
                                    control_label = NULL,
                                    treated_label = NULL,
                                    organelle_col = "final_location",
                                    source_col = "final_source",
                                    transition_min_markers_per_organelle = 5,
                                    transition_marker_sources = c("pRoloc", "DOMABC", "GO_CC_high_conf", "User supplied", "Synthetic marker")) {
  avg_list <- make_condition_average(exprs_mat, pheno_df, treatment_col, fraction_col)
  if (is.null(control_label)) control_label <- names(avg_list)[1]
  if (is.null(treated_label)) treated_label <- names(avg_list)[2]

  if (!control_label %in% names(avg_list) || !treated_label %in% names(avg_list)) {
    stop("Selected control/treatment labels are not available in the averaged data.", call. = FALSE)
  }

  if (identical(control_label, treated_label)) stop("Control and treatment must differ.", call. = FALSE)
  ctrl_mat <- avg_list[[control_label]]
  treat_mat <- avg_list[[treated_label]]
  shared <- intersect(colnames(ctrl_mat), colnames(treat_mat))
  if (length(shared) < 3) stop("At least three shared fractions are required.", call. = FALSE)
  ctrl_mat <- ctrl_mat[, shared, drop = FALSE]
  treat_mat <- treat_mat[, shared, drop = FALSE]

  feature_df <- as.data.frame(feature_df, stringsAsFactors = FALSE)
  if (!"UniqueID" %in% colnames(feature_df)) feature_df$UniqueID <- rownames(feature_df)
  rownames(feature_df) <- feature_df$UniqueID

  if (!organelle_col %in% colnames(feature_df)) {
    stop("Organelle column not found: ", organelle_col, call. = FALSE)
  }

  reference_marker_df <- feature_df |>
    dplyr::filter(
      is_valid_location(.data[[organelle_col]]),
      .data$UniqueID %in% rownames(ctrl_mat)
    )

  if (!is.null(source_col) && source_col %in% colnames(reference_marker_df)) {
    reference_marker_df <- reference_marker_df |>
      dplyr::filter(.data[[source_col]] %in% transition_marker_sources)
  }

  mr_hit_ids_all <- character(0)
  if (!is.null(mr_result) && all(c("UniqueID", "Hit") %in% colnames(mr_result))) {
    mr_hit_ids_all <- mr_result |>
      dplyr::filter(.data$Hit %in% TRUE) |>
      dplyr::pull(.data$UniqueID)
  }

  complete_ref <- rownames(ctrl_mat)[apply(ctrl_mat, 1, function(x) all(is.finite(x)))]
  reference_marker_df <- reference_marker_df[reference_marker_df$UniqueID %in% complete_ref, , drop = FALSE]

  reference_marker_df_stable <- reference_marker_df |>
    dplyr::filter(!(.data$UniqueID %in% mr_hit_ids_all))

  if (nrow(reference_marker_df_stable) > 0) {
    reference_marker_df <- reference_marker_df_stable
  } else {
    stop("No non-MR-hit reference markers remain. Review the reference annotation.", call. = FALSE)
  }

  reference_marker_counts <- reference_marker_df |>
    dplyr::count(.data[[organelle_col]], name = "n_reference_markers") |>
    dplyr::arrange(dplyr::desc(.data$n_reference_markers))
  names(reference_marker_counts)[1] <- "final_location"

  valid_reference_locations <- reference_marker_counts$final_location[
    reference_marker_counts$n_reference_markers >= transition_min_markers_per_organelle
  ]

  reference_marker_df <- reference_marker_df |>
    dplyr::filter(.data[[organelle_col]] %in% valid_reference_locations)

  if (length(unique(reference_marker_df[[organelle_col]])) < 2) {
    stop("Fewer than two organelle classes have enough reference markers for transition analysis.", call. = FALSE)
  }

  ref_centroids <- build_marker_centroids(
    mat = ctrl_mat,
    feature_df = reference_marker_df,
    organelle_col = organelle_col,
    protein_id_col = "UniqueID"
  )

  ctrl_pred <- standardize_prediction_table(predict_locations(ctrl_mat, ref_centroids), location_col = "Control")
  treat_pred <- standardize_prediction_table(predict_locations(treat_mat, ref_centroids), location_col = "Treatment")

  ctrl_pred <- ctrl_pred[, c("UniqueID", "Control", setdiff(colnames(ctrl_pred), c("UniqueID", "Control"))), drop = FALSE]
  treat_pred <- treat_pred[, c("UniqueID", "Treatment", setdiff(colnames(treat_pred), c("UniqueID", "Treatment"))), drop = FALSE]

  feature_annotation_cols <- unique(intersect(
    c("UniqueID", "Protein.ID", "Gene.Name", organelle_col, "final_location", "final_source", "annotation_source", "markers", "DOMABC"),
    colnames(feature_df)
  ))

  if (!is.null(mr_result) && "UniqueID" %in% colnames(mr_result)) {
    mr_keep <- intersect(
      c("UniqueID", "Combined_P", "FDR", "M_score", "R_score", "Significant_replicates", "Hit"),
      colnames(mr_result)
    )
    validate_ids(mr_result$UniqueID, "MR result IDs")
    mr_use <- mr_result[, mr_keep, drop = FALSE]
  } else {
    mr_use <- data.frame(UniqueID = rownames(ctrl_mat), stringsAsFactors = FALSE)
  }

  transition_df <- ctrl_pred[, c("UniqueID", "Control"), drop = FALSE] |>
    dplyr::inner_join(treat_pred[, c("UniqueID", "Treatment"), drop = FALSE], by = "UniqueID") |>
    dplyr::left_join(mr_use, by = "UniqueID") |>
    dplyr::left_join(feature_df[, feature_annotation_cols, drop = FALSE], by = "UniqueID")

  if (!"Hit" %in% colnames(transition_df)) transition_df$Hit <- FALSE
  if (!"FDR" %in% colnames(transition_df)) transition_df$FDR <- NA_real_
  if (!"Significant_replicates" %in% colnames(transition_df)) transition_df$Significant_replicates <- NA_real_

  transition_df <- transition_df |>
    dplyr::mutate(
      Transition = paste(.data$Control, .data$Treatment, sep = " -> "),
      transition = .data$Transition,
      Reassigned = is_valid_location(.data$Control) & is_valid_location(.data$Treatment) & .data$Control != .data$Treatment,
      Hit = .data$Hit %in% TRUE,
      Hit_strict = .data$Hit %in% TRUE & !is.na(.data$FDR) & .data$FDR < 0.05 & !is.na(.data$Significant_replicates) & .data$Significant_replicates >= 2,
      Hit_relaxed = .data$Hit %in% TRUE & !is.na(.data$FDR) & .data$FDR < 0.10
    )

  merged_df <- merge_feature_mr_transition(feature_df, mr_result, transition_df)

  check_df <- merged_df |>
    dplyr::filter(
      is_valid_location(.data[[organelle_col]]),
      is_valid_location(.data$Control)
    )

  overall_consistency <- if (nrow(check_df) > 0) {
    mean(check_df[[organelle_col]] == check_df$Control, na.rm = TRUE)
  } else {
    NA_real_
  }

  consistency_by_organelle <- check_df |>
    dplyr::mutate(consistent = .data[[organelle_col]] == .data$Control) |>
    dplyr::group_by(.data[[organelle_col]]) |>
    dplyr::summarise(
      n_proteins = dplyr::n(),
      n_consistent = sum(.data$consistent, na.rm = TRUE),
      n_inconsistent = sum(!.data$consistent, na.rm = TRUE),
      consistency_rate = n_consistent / n_proteins,
      .groups = "drop"
    ) |>
    dplyr::arrange(.data$consistency_rate)
  if (ncol(consistency_by_organelle) > 0) names(consistency_by_organelle)[1] <- "final_location"

  organelle_summary <- summarize_organelle_hits(merged_df, organelle_col = organelle_col)

  list(
    avg_list = avg_list,
    ctrl_mat = ctrl_mat,
    treat_mat = treat_mat,
    ref_centroids = ref_centroids,
    reference_marker_df = reference_marker_df,
    reference_marker_counts = reference_marker_counts,
    ctrl_pred = ctrl_pred,
    treat_pred = treat_pred,
    transition_df = transition_df,
    merged_df = merged_df,
    overall_consistency = overall_consistency,
    consistency_by_organelle = consistency_by_organelle,
    organelle_summary = organelle_summary
  )
}

merge_feature_mr_transition <- function(feature_df, mr_result = NULL, transition_df = NULL) {
  out <- as.data.frame(feature_df, stringsAsFactors = FALSE)

  if (!"UniqueID" %in% colnames(out)) {
    out$UniqueID <- rownames(out)
  }

  out <- out[, !duplicated(colnames(out)), drop = FALSE]

  if (!is.null(mr_result)) {
    mr_keep <- intersect(
      c("UniqueID", "Combined_P", "FDR", "M_score", "R_score", "Significant_replicates", "Hit"),
      colnames(mr_result)
    )

    mr_use <- as.data.frame(mr_result[, mr_keep, drop = FALSE], stringsAsFactors = FALSE)
    mr_use <- mr_use[, !duplicated(colnames(mr_use)), drop = FALSE]
    mr_use <- dplyr::distinct(mr_use, UniqueID, .keep_all = TRUE)

    mr_cols_to_remove <- setdiff(colnames(mr_use), "UniqueID")
    out <- out[, setdiff(colnames(out), mr_cols_to_remove), drop = FALSE]

    out <- dplyr::left_join(out, mr_use, by = "UniqueID")
  }

  if (!is.null(transition_df)) {
    trans_keep <- intersect(
      c("UniqueID", "Control", "Treatment", "Transition", "transition", "Reassigned", "Hit_strict", "Hit_relaxed"),
      colnames(transition_df)
    )

    trans_use <- as.data.frame(transition_df[, trans_keep, drop = FALSE], stringsAsFactors = FALSE)
    trans_use <- trans_use[, !duplicated(colnames(trans_use)), drop = FALSE]
    trans_use <- dplyr::distinct(trans_use, UniqueID, .keep_all = TRUE)

    trans_cols_to_remove <- setdiff(colnames(trans_use), "UniqueID")
    out <- out[, setdiff(colnames(out), trans_cols_to_remove), drop = FALSE]

    out <- dplyr::left_join(out, trans_use, by = "UniqueID")
  }

  out
}

summarize_organelle_hits <- function(merged_df, organelle_col = "final_location") {
  if (!"Hit" %in% colnames(merged_df)) merged_df$Hit <- FALSE
  if (!"Reassigned" %in% colnames(merged_df)) merged_df$Reassigned <- FALSE
  if (!"M_score" %in% colnames(merged_df)) merged_df$M_score <- NA_real_
  if (!"R_score" %in% colnames(merged_df)) merged_df$R_score <- NA_real_
  if (!"FDR" %in% colnames(merged_df)) merged_df$FDR <- NA_real_

  out <- merged_df |>
    dplyr::filter(!is.na(.data[[organelle_col]]), .data[[organelle_col]] != "") |>
    dplyr::group_by(.data[[organelle_col]]) |>
    dplyr::summarise(
      n_proteins = dplyr::n(),
      n_mr_hits = sum(.data$Hit %in% TRUE, na.rm = TRUE),
      n_reassigned = sum(.data$Reassigned %in% TRUE, na.rm = TRUE),
      n_reassigned_mr_hits = sum(.data$Hit %in% TRUE & .data$Reassigned %in% TRUE, na.rm = TRUE),
      hit_fraction = n_mr_hits / n_proteins,
      transition_hit_fraction = n_reassigned_mr_hits / n_proteins,
      median_M_score = stats::median(.data$M_score, na.rm = TRUE),
      median_R_score = stats::median(.data$R_score, na.rm = TRUE),
      median_FDR = stats::median(.data$FDR, na.rm = TRUE),
      .groups = "drop"
    ) |>
    dplyr::arrange(dplyr::desc(.data$transition_hit_fraction))

  if (ncol(out) > 0) names(out)[1] <- organelle_col
  out
}

run_svm_classification <- function(exprs_mat,
                                   feature_df,
                                   organelle_col = "consensus_location",
                                   prob = TRUE,
                                   cost = 10,
                                   gamma = NULL,
                                   seed = 1701) {
  check_packages("e1071", stop_on_missing = TRUE)
  if (!organelle_col %in% colnames(feature_df)) {
    stop("Column not found in feature_df: ", organelle_col, call. = FALSE)
  }

  feature_df <- align_metadata(feature_df, rownames(exprs_mat), "UniqueID")
  withr::local_seed(seed)
  labels <- as.character(feature_df[[organelle_col]])
  known_idx <- which(is_valid_location(labels))
  if (length(known_idx) < 20) {
    stop("Not enough marker proteins for SVM training.", call. = FALSE)
  }

  train_expr <- exprs_mat[known_idx, , drop = FALSE]
  train_labels <- factor(labels[known_idx])

  good_train <- stats::complete.cases(train_expr) & apply(train_expr, 1, function(x) all(is.finite(x)))
  train_expr <- train_expr[good_train, , drop = FALSE]
  train_labels <- droplevels(train_labels[good_train])

  if (nlevels(train_labels) < 2 || any(table(train_labels) < 3))
    stop("SVM needs at least two classes with three complete markers per class.", call. = FALSE)
  keep_cols <- apply(train_expr, 2, stats::sd, na.rm = TRUE) > 0
  keep_cols[is.na(keep_cols)] <- FALSE
  if (!any(keep_cols)) stop("SVM training has no variable columns.", call. = FALSE)
  train_expr <- train_expr[, keep_cols, drop = FALSE]
  full_expr <- exprs_mat[, keep_cols, drop = FALSE]

  for (j in seq_len(ncol(full_expr))) {
    x <- full_expr[, j]
    bad <- is.na(x) | !is.finite(x)
    if (any(bad)) {
      x[bad] <- stats::median(train_expr[, j], na.rm = TRUE)
      full_expr[, j] <- x
    }
  }

  if (is.null(gamma)) gamma <- 1 / ncol(train_expr)


  svm_model <- e1071::svm(
    x = train_expr,
    y = train_labels,
    kernel = "radial",
    cost = cost,
    gamma = gamma,
    probability = prob,
    cross = 0,
    scale = TRUE
  )

  pred <- predict(svm_model, full_expr, probability = prob)
  feature_df$SVM_location <- as.character(pred)

  if (prob) {
    prob_matrix <- attr(pred, "probabilities")
    feature_df$SVM_confidence <- prob_matrix[cbind(seq_len(nrow(prob_matrix)), match(as.character(pred), colnames(prob_matrix)))]
  } else {
    feature_df$SVM_confidence <- NA_real_
  }

  list(feature_df = feature_df, model = svm_model, keep_cols = keep_cols,
       settings = list(cost = cost, gamma = gamma, seed = seed, kernel = "radial", performance_validation = "Not performed"))
}

is_valid_location <- function(x) {
  y <- tolower(trimws(as.character(x)))
  !is.na(y) & !(y %in% c("", "unknown", "unassigned", "na", "none"))
}

standardize_prediction_table <- function(pred_df, location_col) {
  pred_df <- as.data.frame(pred_df, stringsAsFactors = FALSE)

  if (!"UniqueID" %in% colnames(pred_df)) {
    if (!is.null(rownames(pred_df)) && all(rownames(pred_df) != "")) {
      pred_df$UniqueID <- rownames(pred_df)
    } else {
      stop("Prediction table must contain UniqueID or row names.", call. = FALSE)
    }
  }

  location_candidates <- intersect(
    c("Location", "predicted_location", "Predicted", "Predicted_location", "best_location", "Best_location"),
    colnames(pred_df)
  )

  if (length(location_candidates) == 0) {
    stop(
      "Could not identify the predicted-location column. Expected one of: Location, predicted_location, Predicted, Predicted_location, best_location, Best_location.",
      call. = FALSE
    )
  }

  names(pred_df)[names(pred_df) == location_candidates[1]] <- location_col
  pred_df[, !duplicated(colnames(pred_df)), drop = FALSE]
}


classify_mr_hits <- function(result, movement_cutoff = -log10(0.05),
                            reproducibility_cutoff = 0.6, min_significant_replicates = 2) {
  result$Hit <- is.finite(result$M_score) & is.finite(result$R_score) &
    result$M_score >= movement_cutoff & result$R_score >= reproducibility_cutoff &
    !is.na(result$Significant_replicates) & result$Significant_replicates >= min_significant_replicates
  result
}

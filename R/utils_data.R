# =============================================================================
# File: R/utils_data.R
# Project: OrganelleScopeR
# Version: 1.0.0
# Date: 2026-12-23
# Author: Benbo Gao <gaobenbo@gmail.com>
# Organization: Biomedical Research Center of Sir Run Run Shaw Hospital,
#   Zhejiang University School of Medicine, Hangzhou 310016
# Copyright (c) 2026 Benbo Gao. Licensed under the MIT License.
# Purpose: Input data loading, preparation, and validation utilities.
# =============================================================================

load_rdata_objects <- function(path) {
  if (tolower(tools::file_ext(path)) == "rds") {
    out <- readRDS(path)
    if (!is.list(out)) stop("RDS input must contain a named data bundle.", call. = FALSE)
    return(out)
  }
  env <- new.env(parent = baseenv())
  base::load(path, envir = env)
  base::as.list(env)
}

validate_organelle_objects <- function(objects) {
  required_prepared <- c("exprs_norm", "pheno_df", "feature_df")
  required_raw_core <- c("data_results", "data_wide")

  missing_prepared <- setdiff(required_prepared, names(objects))
  missing_raw_core <- setdiff(required_raw_core, names(objects))

  prepared_ok <- length(missing_prepared) == 0
  raw_ok <- length(missing_raw_core) == 0

  mode <- if (prepared_ok) {
    "prepared"
  } else if (raw_ok) {
    "xomics_raw"
  } else {
    "invalid"
  }

  list(
    ok = prepared_ok || raw_ok,
    mode = mode,
    prepared_ok = prepared_ok,
    xomics_ok = raw_ok,
    missing = if (prepared_ok || raw_ok) character(0) else unique(c(missing_prepared, missing_raw_core)),
    missing_prepared = missing_prepared,
    missing_xomics_full = setdiff(c("data_long", "data_results", "data_wide", "MetaData", "ProteinGeneName", "results_long"), names(objects)),
    missing_xomics_core = missing_raw_core,
    required_prepared = required_prepared,
    required_xomics_full = c("data_long", "data_results", "data_wide", "MetaData", "ProteinGeneName", "results_long"),
    required_xomics_core = required_raw_core,
    available = names(objects)
  )
}

as_organelle_bundle <- function(objects,
                            species = getOption("OrganelleScopeR.species", "mouse"),
                            svm_confidence_cutoff = 0.7,
                            go_confidence_cutoff = 0.6) {
  validation <- validate_organelle_objects(objects)

  if (!validation$ok) {
    stop(
      paste0(
        "Uploaded RData is not recognized.\n\n",
        "Option A, prepared app data, requires: ",
        paste(validation$required_prepared, collapse = ", "), "\n",
        "Missing prepared objects: ",
        paste(validation$missing_prepared, collapse = ", "), "\n\n",
        "Option B, xOmics raw data, requires at least: ",
        paste(validation$required_xomics_core, collapse = ", "), "\n",
        "Missing xOmics core objects: ",
        paste(validation$missing_xomics_core, collapse = ", ")
      ),
      call. = FALSE
    )
  }

  if (validation$mode == "prepared") {
    return(as_prepared_organelle_bundle(objects))
  }

  if (validation$mode == "xomics_raw") {
    return(as_xomics_organelle_bundle(
      objects = objects,
      species = species,
      svm_confidence_cutoff = svm_confidence_cutoff,
      go_confidence_cutoff = go_confidence_cutoff
    ))
  }

  stop("Unsupported input object mode.", call. = FALSE)
}

as_prepared_organelle_bundle <- function(objects) {
  x <- objects$exprs_norm
  if (is.data.frame(x) && !all(vapply(x, is.numeric, logical(1))))
    stop("Expression columns must be numeric; identifiers belong in row names.", call. = FALSE)
  x <- as.matrix(x)
  if (!is.numeric(x) || !length(x)) stop("exprs_norm must be a nonempty numeric matrix.", call. = FALSE)
  validate_ids(rownames(x), "Expression protein IDs")
  validate_ids(colnames(x), "Expression sample IDs")
  if (any(is.infinite(x))) stop("Infinite expression values are not supported; use NA for missing values.", call. = FALSE)
  pd <- align_metadata(objects$pheno_df, colnames(x), "sampleid")
  fd <- align_metadata(objects$feature_df, rownames(x), "UniqueID")
  if (!"Protein.ID" %in% names(fd)) fd$Protein.ID <- fd$UniqueID
  if (!"Gene.Name" %in% names(fd)) fd$Gene.Name <- NA_character_
  if (is.null(get_organelle_col(fd))) fd$final_location <- "Unassigned"
  if (!"final_source" %in% names(fd)) fd$final_source <- "User supplied"
  # Standard column aliases keep the simple profile modules usable.
  for (nm in c("Treatments", "Replicate", "Fraction")) {
    candidates <- switch(nm, Treatments = c("Condition", "Treatment", "condition"),
      Replicate = c("replicate", "BioRep", "Pair"), Fraction = c("fraction", "FractionID"))
    if (!nm %in% names(pd)) {
      hit <- guess_column(pd, candidates)
      if (!is.null(hit)) pd[[nm]] <- pd[[hit]]
    }
  }
  objects$exprs_norm <- x; objects$pheno_df <- pd; objects$feature_df <- fd
  list(mode = "prepared", exprs_norm = x, pheno_df = pd, feature_df = fd,
       objects = objects, provenance = list(software = "OrganelleScopeR", version = "1.0.0",
       input_scale = objects$input_scale %||% objects$provenance$input_scale %||% "User supplied normalized values",
       missing_values = sum(is.na(x)), preprocessing = "Values preserved"))
}

as_xomics_organelle_bundle <- function(objects,
                                   species = getOption("OrganelleScopeR.species", "mouse"),
                                   svm_confidence_cutoff = 0.7,
                                   go_confidence_cutoff = 0.6) {
  required_core <- c("data_results", "data_wide")
  missing_core <- setdiff(required_core, names(objects))

  if (length(missing_core) > 0) {
    stop("Raw RData is missing required object(s): ", paste(missing_core, collapse = ", "), call. = FALSE)
  }

  data_results <- as.data.frame(objects$data_results, stringsAsFactors = FALSE)
  data_wide <- as.data.frame(objects$data_wide, stringsAsFactors = FALSE)

  MetaData <- if ("MetaData" %in% names(objects)) {
    as.data.frame(objects$MetaData, stringsAsFactors = FALSE)
  } else if ("pheno_df" %in% names(objects)) {
    as.data.frame(objects$pheno_df, stringsAsFactors = FALSE)
  } else {
    infer_metadata_from_data_wide(data_wide)
  }

  data_results <- normalize_data_results_columns(data_results)

  exprs_mat <- make_exprs_matrix_from_data_wide(
    data_wide = data_wide,
    data_results = data_results,
    MetaData = MetaData
  )

  data_results <- align_data_results_to_exprs(
    data_results = data_results,
    exprs_mat = exprs_mat
  )

  rownames(exprs_mat) <- data_results$UniqueID
  exprs_norm <- if (identical(objects$profile_scaling, "row_zscore")) row_zscore_matrix(exprs_mat) else exprs_mat

  feature_df <- build_feature_df_from_xomics(
    data_results = data_results,
    exprs_norm = exprs_norm,
    objects = objects,
    species = species,
    svm_confidence_cutoff = svm_confidence_cutoff,
    go_confidence_cutoff = go_confidence_cutoff
  )

  pheno_df <- build_pheno_df_from_metadata(
    MetaData = MetaData,
    sample_ids = colnames(exprs_norm)
  )

  common_samples <- intersect(colnames(exprs_norm), rownames(pheno_df))
  if (length(common_samples) == 0) {
    stop("No overlap between data_wide sample columns and sample metadata.", call. = FALSE)
  }

  exprs_norm <- exprs_norm[, common_samples, drop = FALSE]
  pheno_df <- pheno_df[common_samples, , drop = FALSE]

  common_proteins <- intersect(rownames(exprs_norm), rownames(feature_df))
  if (length(common_proteins) == 0) {
    stop("No overlap between expression matrix proteins and feature_df.", call. = FALSE)
  }

  exprs_norm <- exprs_norm[common_proteins, , drop = FALSE]
  feature_df <- feature_df[common_proteins, , drop = FALSE]

  objects$exprs_norm <- exprs_norm
  objects$pheno_df <- pheno_df
  objects$feature_df <- feature_df
  objects$data_result <- data_results

  out <- as_prepared_organelle_bundle(objects)
  out$mode <- "xomics"
  out$provenance$preprocessing <- objects$profile_scaling %||% "none"
  out$provenance$species <- species
  out
}

normalize_data_results_columns <- function(data_results) {
  if (!"UniqueID" %in% colnames(data_results)) {
    if ("Unique.ID" %in% colnames(data_results)) {
      data_results$UniqueID <- data_results$Unique.ID
    } else {
      stop("data_results requires an explicit UniqueID column.", call. = FALSE)
    }
  }

  if (!"Protein.ID" %in% colnames(data_results)) {
    protein_col <- guess_column(
      data_results,
      c("Protein.ID", "ProteinID", "Protein", "Accession", "Majority.protein.IDs")
    )

    if (!is.null(protein_col)) {
      data_results$Protein.ID <- data_results[[protein_col]]
    } else {
      data_results$Protein.ID <- data_results$UniqueID
    }
  }

  if (!"Gene.Name" %in% colnames(data_results)) {
    gene_col <- guess_column(
      data_results,
      c("Gene.Name", "Gene.names", "Gene", "Genes", "SYMBOL", "gene_symbol")
    )

    if (!is.null(gene_col)) {
      data_results$Gene.Name <- data_results[[gene_col]]
    } else {
      data_results$Gene.Name <- NA_character_
    }
  }

  data_results$UniqueID <- as.character(data_results$UniqueID)
  data_results$Protein.ID <- as.character(data_results$Protein.ID)
  data_results$Gene.Name <- as.character(data_results$Gene.Name)



  validate_ids(data_results$UniqueID, "data_results protein IDs")

  data_results
}

make_exprs_matrix_from_data_wide <- function(data_wide, data_results, MetaData) {
  samples <- if ("sampleid" %in% names(MetaData)) as.character(MetaData$sampleid) else rownames(MetaData)
  validate_ids(samples, "Metadata sample IDs")
  if (!all(samples %in% names(data_wide))) stop("Some metadata samples are absent from data_wide.", call. = FALSE)
  ids <- if ("UniqueID" %in% names(data_wide)) as.character(data_wide$UniqueID) else rownames(data_wide)
  validate_ids(ids, "data_wide protein IDs")
  validate_ids(data_results$UniqueID, "data_results protein IDs")
  if (!setequal(ids, data_results$UniqueID))
    stop("data_wide row names or UniqueID must match data_results$UniqueID exactly. Row position is not an identifier.", call. = FALSE)
  if (!all(vapply(data_wide[samples], is.numeric, logical(1)))) stop("Sample columns must be numeric.", call. = FALSE)
  x <- as.matrix(data_wide[match(data_results$UniqueID, ids), samples, drop = FALSE])
  rownames(x) <- data_results$UniqueID
  x
}

align_data_results_to_exprs <- function(data_results, exprs_mat) {
  validate_ids(data_results$UniqueID, "data_results protein IDs")
  idx <- match(rownames(exprs_mat), data_results$UniqueID)
  if (anyNA(idx)) stop("Unmatched protein IDs in data_results.", call. = FALSE)
  data_results[idx, , drop = FALSE]
}

row_zscore_matrix <- function(mat) {
  mat <- as.matrix(mat)
  if (!is.numeric(mat)) stop("A numeric matrix is required.", call. = FALSE)
  mu <- rowMeans(mat, na.rm = TRUE)
  s <- apply(mat, 1, stats::sd, na.rm = TRUE)
  s[!is.finite(s) | s == 0] <- 1
  out <- sweep(sweep(mat, 1, mu, "-"), 1, s, "/")
  out[!is.finite(out)] <- NA_real_
  out
}

build_feature_df_from_xomics <- function(data_results,
                                         exprs_norm,
                                         objects,
                                         species = "mouse",
                                         svm_confidence_cutoff = 0.7,
                                         go_confidence_cutoff = 0.6) {
  if (!is.null(get_organelle_col(data_results))) {
    fd <- align_metadata(data_results, rownames(exprs_norm), "UniqueID")
    if (!"final_source" %in% names(fd)) fd$final_source <- "User supplied"
    return(fd)
  }
  go_anno <- run_go_organelle_annotation(
    genes = data_results$Gene.Name,
    species = species
  )

  go_keep <- intersect(c("SYMBOL", "Primary_location", "Secondary_location", "Confidence"), colnames(go_anno))
  data_result <- dplyr::left_join(
    data_results,
    go_anno[, go_keep, drop = FALSE],
    by = c("Gene.Name" = "SYMBOL")
  )

  data_result$Primary_location[is.na(data_result$Primary_location)] <- "unknown"
  data_result$Secondary_location[is.na(data_result$Secondary_location)] <- NA_character_
  data_result$Confidence[is.na(data_result$Confidence)] <- 0

  feature_cols <- intersect(
    c("UniqueID", "Protein.ID", "Gene.Name", "Primary_location", "Secondary_location", "Confidence"),
    colnames(data_result)
  )

  feature_df <- as.data.frame(data_result[, feature_cols, drop = FALSE], stringsAsFactors = FALSE)
  feature_df$UniqueID <- as.character(feature_df$UniqueID)
  validate_ids(feature_df$UniqueID, "Feature IDs")
  rownames(feature_df) <- feature_df$UniqueID

  feature_df$markers <- get_proloc_markers_safe(
    protein_ids = feature_df$Protein.ID,
    species = species
  )

  feature_df$DOMABC <- get_domabc_annotation_safe(
    feature_df = feature_df,
    objects = objects
  )

  feature_df$GO_primary_clean <- standardize_location_safe(feature_df$Primary_location)
  feature_df$GO_secondary_clean <- standardize_location_safe(feature_df$Secondary_location)
  feature_df$pRoloc_clean <- standardize_location_safe(feature_df$markers)
  feature_df$DOMABC_clean <- standardize_location_safe(feature_df$DOMABC)

  feature_df$consensus_location <- "Unknown"

  idx <- feature_df$pRoloc_clean != "Unknown"
  feature_df$consensus_location[idx] <- feature_df$pRoloc_clean[idx]

  idx <- feature_df$consensus_location == "Unknown" & feature_df$DOMABC_clean != "Unknown"
  feature_df$consensus_location[idx] <- feature_df$DOMABC_clean[idx]

  idx <- feature_df$consensus_location == "Unknown" &
    feature_df$GO_primary_clean != "Unknown" &
    feature_df$Confidence >= go_confidence_cutoff
  feature_df$consensus_location[idx] <- feature_df$GO_primary_clean[idx]

  feature_df$annotation_source <- dplyr::case_when(
    feature_df$pRoloc_clean != "Unknown" ~ "pRoloc",
    feature_df$DOMABC_clean != "Unknown" ~ "DOMABC",
    feature_df$GO_primary_clean != "Unknown" & feature_df$Confidence >= go_confidence_cutoff ~ "GO_CC_high_conf",
    TRUE ~ "Unknown"
  )

  feature_df <- run_svm_annotation_safe(
    exprs_norm = exprs_norm,
    feature_df = feature_df,
    organelle_col = "consensus_location"
  )

  feature_df$SVM_location <- as.character(feature_df$SVM_location)

  feature_df$final_location <- dplyr::case_when(
    feature_df$consensus_location != "Unknown" ~ feature_df$consensus_location,
    !is.na(feature_df$SVM_confidence) &
      feature_df$SVM_confidence >= svm_confidence_cutoff &
      !is.na(feature_df$SVM_location) &
      is_valid_location(feature_df$SVM_location) ~ feature_df$SVM_location,
    TRUE ~ "Unassigned"
  )

  feature_df$final_source <- dplyr::case_when(
    feature_df$consensus_location != "Unknown" ~ feature_df$annotation_source,
    !is.na(feature_df$SVM_confidence) & feature_df$SVM_confidence >= svm_confidence_cutoff & is_valid_location(feature_df$SVM_location) ~ "SVM_high_conf",
    TRUE ~ "Unassigned"
  )

  feature_df
}

build_pheno_df_from_metadata <- function(MetaData,
                                         sample_ids) {
  MetaData <- as.data.frame(MetaData, stringsAsFactors = FALSE)

  if (!"sampleid" %in% colnames(MetaData)) {
    MetaData$sampleid <- rownames(MetaData)
  }

  MetaData$sampleid <- as.character(MetaData$sampleid)

  idx <- match(sample_ids, MetaData$sampleid)
  keep <- !is.na(idx)

  if (!any(keep)) {
    stop("No data_wide sample columns match MetaData$sampleid.", call. = FALSE)
  }

  pheno_df <- MetaData[idx[keep], , drop = FALSE]
  rownames(pheno_df) <- pheno_df$sampleid

  drop_cols <- intersect(c("Order", "ComparePairs"), colnames(pheno_df))
  if (length(drop_cols) > 0) {
    pheno_df <- pheno_df[, setdiff(colnames(pheno_df), drop_cols), drop = FALSE]
  }

  pheno_df
}

default_organelle_keywords <- function() {
  list(
    nucleus = c("nucleus", "nucleolus", "nucleoplasm", "nuclear", "chromatin", "chromosome"),
    mitochondria = c("mitochondrion", "mitochondrial", "mitochondria"),
    cytoplasm = c("cytoplasm", "cytosol", "cytoplasmic"),
    plasma_membrane = c("plasma membrane", "cell surface", "cell membrane"),
    ER = c("endoplasmic reticulum", "er membrane", "rough er", "smooth er"),
    Golgi = c("golgi", "golgi apparatus", "golgi stack", "trans-golgi", "cis-golgi"),
    lysosome = c("lysosome", "lysosomal"),
    endosome = c("endosome", "endosomal"),
    peroxisome = c("peroxisome", "peroxisomal"),
    extracellular = c("extracellular", "secreted", "extracellular space"),
    ribosome = c("ribosome", "ribosomal"),
    cytoskeleton = c("cytoskeleton", "actin", "microtubule", "intermediate filament")
  )
}

get_orgdb_safe <- function(species = "mouse") {
  species <- tolower(species)

  if (species %in% c("mouse", "mus musculus", "mmu")) {
    if (requireNamespace("org.Mm.eg.db", quietly = TRUE)) {
      return(org.Mm.eg.db::org.Mm.eg.db)
    }
  }

  if (species %in% c("human", "homo sapiens", "hsa")) {
    if (requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
      return(org.Hs.eg.db::org.Hs.eg.db)
    }
  }

  if (species %in% c("rat", "rattus norvegicus", "rno")) {
    if (requireNamespace("org.Rn.eg.db", quietly = TRUE)) {
      return(org.Rn.eg.db::org.Rn.eg.db)
    }
  }

  NULL
}

run_go_organelle_annotation <- function(genes,
                                        species = "mouse",
                                        organelle_keywords = default_organelle_keywords()) {
  genes <- unique(as.character(genes))
  genes <- genes[!is.na(genes) & genes != ""]

  organelle_cols <- names(organelle_keywords)

  empty_result <- data.frame(
    SYMBOL = genes,
    stringsAsFactors = FALSE
  )

  for (org in organelle_cols) {
    empty_result[[org]] <- 0
  }

  empty_result$Primary_location <- "unknown"
  empty_result$Secondary_location <- NA_character_
  empty_result$Confidence <- 0

  if (!length(genes)) return(empty_result)
  OrgDb <- get_orgdb_safe(species)

  if (is.null(OrgDb) ||
      !requireNamespace("AnnotationDbi", quietly = TRUE) ||
      !requireNamespace("GO.db", quietly = TRUE)) {
    warning("GO annotation unavailable: install AnnotationDbi, GO.db and the selected organism package.", call. = FALSE)
    return(empty_result)
  }

  go_data <- tryCatch(
    AnnotationDbi::select(
      OrgDb,
      keys = genes,
      columns = c("GO", "ONTOLOGY"),
      keytype = "SYMBOL"
    ),
    error = function(e) { warning(conditionMessage(e), call. = FALSE); NULL }
  )

  if (is.null(go_data) || nrow(go_data) == 0) {
    warning("GO annotation unavailable: install AnnotationDbi, GO.db and the selected organism package.", call. = FALSE)
    return(empty_result)
  }

  go_data <- as.data.frame(go_data, stringsAsFactors = FALSE)
  go_data <- go_data[go_data$ONTOLOGY == "CC" & !is.na(go_data$GO), , drop = FALSE]

  if (nrow(go_data) == 0) {
    return(empty_result)
  }

  unique_gos <- unique(go_data$GO)

  go_terms <- tryCatch(
    AnnotationDbi::Term(GO.db::GOTERM[unique_gos]),
    error = function(e) { warning(conditionMessage(e), call. = FALSE); NULL }
  )

  if (is.null(go_terms)) {
    return(empty_result)
  }

  go_dict <- stats::setNames(as.character(go_terms), names(go_terms))
  go_data$TERM <- go_dict[go_data$GO]
  go_data$TERM_lower <- tolower(as.character(go_data$TERM))

  go_split <- split(go_data$TERM_lower, go_data$SYMBOL)

  result <- data.frame(
    SYMBOL = genes,
    stringsAsFactors = FALSE
  )

  for (org in organelle_cols) {
    keywords <- tolower(organelle_keywords[[org]])
    pattern <- paste0("\\b(", paste0(keywords, collapse = "|"), ")\\b")

    result[[org]] <- vapply(
      result$SYMBOL,
      function(g) {
        terms <- go_split[[g]]

        if (is.null(terms) || length(terms) == 0) {
          return(0)
        }

        sum(grepl(pattern, terms, ignore.case = TRUE), na.rm = TRUE)
      },
      numeric(1)
    )
  }

  score_mat <- as.matrix(result[, organelle_cols, drop = FALSE])
  row_sums <- rowSums(score_mat, na.rm = TRUE)

  prob_mat <- score_mat
  valid <- row_sums > 0

  prob_mat[valid, ] <- sweep(score_mat[valid, , drop = FALSE], 1, row_sums[valid], "/")
  prob_mat[!valid, ] <- 0

  result[, organelle_cols] <- as.data.frame(prob_mat)

  specificity_rank <- c(
    mitochondria = 10,
    lysosome = 10,
    peroxisome = 10,
    nucleus = 9,
    ER = 8,
    Golgi = 8,
    endosome = 8,
    plasma_membrane = 7,
    extracellular = 6,
    ribosome = 5,
    cytoskeleton = 5,
    cytoplasm = 1
  )

  result$Primary_location <- vapply(
    seq_len(nrow(result)),
    function(i) {
      scores <- as.numeric(result[i, organelle_cols, drop = TRUE])
      names(scores) <- organelle_cols
      max_score <- max(scores, na.rm = TRUE)

      if (!is.finite(max_score) || max_score == 0) {
        return("unknown")
      }

      tied <- names(scores)[scores == max_score]

      if (length(tied) == 1) {
        return(tied)
      }

      tied[which.max(specificity_rank[tied])]
    },
    character(1)
  )

  result$Confidence <- apply(
    result[, organelle_cols, drop = FALSE],
    1,
    max,
    na.rm = TRUE
  )

  result$Secondary_location <- vapply(
    seq_len(nrow(result)),
    function(i) {
      scores <- as.numeric(result[i, organelle_cols, drop = TRUE])
      names(scores) <- organelle_cols
      scores <- sort(scores, decreasing = TRUE)

      if (length(scores) < 2 || !is.finite(scores[2]) || scores[2] <= 0.15) {
        return(NA_character_)
      }

      names(scores)[2]
    },
    character(1)
  )

  result
}

get_proloc_markers_safe <- function(protein_ids,
                                    species = "mouse") {
  protein_ids <- as.character(protein_ids)
  out <- rep("Unknown", length(protein_ids))

  if (!requireNamespace("pRoloc", quietly = TRUE)) {
    warning("pRoloc is unavailable; no pRoloc labels were added.", call. = FALSE)
    return(out)
  }

  pRoloc_species <- switch(
    tolower(species),
    mouse = "mmus",
    "mus musculus" = "mmus",
    mmu = "mmus",
    human = "hsap",
    "homo sapiens" = "hsap",
    hsa = "hsap",
    rat = "rnor",
    "rattus norvegicus" = "rnor",
    rno = "rnor",
    NA_character_
  )
  if (is.na(pRoloc_species)) return(out)

  markers <- tryCatch(
    pRoloc::pRolocmarkers(pRoloc_species, version = "2"),
    error = function(e) { warning(conditionMessage(e), call. = FALSE); NULL }
  )

  if (is.null(markers)) {
    return(out)
  }

  out <- as.character(markers[protein_ids])
  out[is.na(out) | out == ""] <- "Unknown"
  out
}

get_domabc_annotation_safe <- function(feature_df, objects) {
  out <- rep("Unknown", nrow(feature_df))
  for (tbl in list(objects$data_results, objects$ProteinGeneName)) {
    if (!is.data.frame(tbl)) next
    col <- guess_column(tbl, c("DOMABC", "DOM-ABC"))
    key <- guess_column(tbl, c("Protein.ID", "ProteinID", "Accession"))
    if (is.null(col) || is.null(key)) next
    valid <- !is.na(tbl[[key]]) & !duplicated(tbl[[key]])
    mapped <- as.character(tbl[[col]][valid])[match(feature_df$Protein.ID, as.character(tbl[[key]][valid]))]
    use <- !is.na(mapped) & nzchar(mapped)
    out[use] <- mapped[use]
  }
  out
}

standardize_location_safe <- function(x) { standardize_location(x) }

run_svm_annotation_safe <- function(exprs_norm,
                                    feature_df,
                                    organelle_col = "consensus_location") {
  feature_df$SVM_location <- NA_character_
  feature_df$SVM_confidence <- NA_real_

  if (!exists("run_svm_classification", mode = "function")) {
    feature_df$SVM_location <- "Unknown"
    return(feature_df)
  }

  known_idx <- which(
    !is.na(feature_df[[organelle_col]]) &
      feature_df[[organelle_col]] != "" &
      feature_df[[organelle_col]] != "Unknown" &
      feature_df[[organelle_col]] != "Unassigned"
  )

  if (length(known_idx) < 20) {
    feature_df$SVM_location <- "Unknown"
    return(feature_df)
  }

  svm_results <- tryCatch(
    run_svm_classification(
      exprs_mat = exprs_norm,
      feature_df = feature_df,
      organelle_col = organelle_col,
      prob = TRUE,
      seed = 1701
    ),
    error = function(e) { warning(conditionMessage(e), call. = FALSE); NULL }
  )

  if (is.null(svm_results) || is.null(svm_results$feature_df)) {
    feature_df$SVM_location <- "Unknown"
    return(feature_df)
  }

  svm_results$feature_df
}

bundle_summary <- function(bundle) {
  exprs_norm <- bundle$exprs_norm
  pheno_df <- bundle$pheno_df
  feature_df <- bundle$feature_df

  organelle_col <- if ("final_location" %in% colnames(feature_df)) {
    "final_location"
  } else {
    NULL
  }

  treatment_col <- guess_column(
    pheno_df,
    c("Treatments", "Treatment", "condition", "Condition", "Group")
  )

  fraction_col <- guess_column(
    pheno_df,
    c("Fraction", "fraction", "Frac", "fraction_number")
  )

  replicate_col <- guess_column(
    pheno_df,
    c("Replicate", "replicate", "BioRep", "rep")
  )

  data.frame(
    metric = c(
      "Input mode",
      "Proteins",
      "Samples",
      "Fractions",
      "Treatments",
      "Replicates",
      "Annotated organelles"
    ),
    value = c(
      bundle$mode %||% "unknown",
      nrow(exprs_norm),
      ncol(exprs_norm),
      if (!is.null(fraction_col)) length(unique(pheno_df[[fraction_col]])) else NA_integer_,
      if (!is.null(treatment_col)) length(unique(pheno_df[[treatment_col]])) else NA_integer_,
      if (!is.null(replicate_col)) length(unique(pheno_df[[replicate_col]])) else NA_integer_,
      if (!is.null(organelle_col)) length(unique(feature_df[[organelle_col]])) else NA_integer_
    ),
    stringsAsFactors = FALSE
  )
}

guess_column <- function(df,
                         candidates) {
  if (is.null(df) || !is.data.frame(df)) {
    return(NULL)
  }

  exact_hit <- intersect(candidates, colnames(df))

  if (length(exact_hit) > 0) {
    return(exact_hit[1])
  }

  lower_cols <- tolower(colnames(df))
  lower_candidates <- tolower(candidates)

  idx <- match(lower_candidates, lower_cols)
  idx <- idx[!is.na(idx)]

  if (length(idx) > 0) {
    return(colnames(df)[idx[1]])
  }

  NULL
}

get_organelle_col <- function(feature_df) {
  guess_column(
    feature_df,
    c("final_location", "consensus_location", "SVM_location", "markers", "Primary_location")
  )
}

get_gene_col <- function(feature_df) {
  guess_column(
    feature_df,
    c("Gene.Name", "Gene.names", "Gene", "SYMBOL", "gene_symbol")
  )
}

get_protein_col <- function(feature_df) {
  guess_column(
    feature_df,
    c("Protein.ID", "ProteinID", "Protein", "UniqueID")
  )
}

make_exprs_long <- function(exprs_mat,
                            pheno_df,
                            feature_df) {
  gene_col <- get_gene_col(feature_df)
  organelle_col <- get_organelle_col(feature_df)

  exprs_df <- as.data.frame(exprs_mat, stringsAsFactors = FALSE)
  exprs_df$UniqueID <- rownames(exprs_df)

  feature_use <- as.data.frame(feature_df, stringsAsFactors = FALSE)

  if (!"UniqueID" %in% colnames(feature_use)) {
    feature_use$UniqueID <- rownames(feature_use)
  }

  pheno_use <- as.data.frame(pheno_df, stringsAsFactors = FALSE)
  pheno_use$.sample_key <- rownames(pheno_use)

  if ("sampleid" %in% colnames(pheno_use)) {
    pheno_use$sampleid_original <- pheno_use$sampleid
    pheno_use$sampleid <- NULL
  }

  exprs_long <- tidyr::pivot_longer(
    exprs_df,
    cols = -"UniqueID",
    names_to = "sampleid",
    values_to = "NormIntensity"
  ) |>
    dplyr::left_join(feature_use, by = "UniqueID") |>
    dplyr::left_join(pheno_use, by = c("sampleid" = ".sample_key"))

  if (!is.null(gene_col) && gene_col %in% colnames(exprs_long)) {
    exprs_long$GeneLabel <- exprs_long[[gene_col]]
  } else {
    exprs_long$GeneLabel <- exprs_long$UniqueID
  }

  if (!is.null(organelle_col) && organelle_col %in% colnames(exprs_long)) {
    exprs_long$OrganelleLabel <- exprs_long[[organelle_col]]
  } else {
    exprs_long$OrganelleLabel <- "Unknown"
  }

  exprs_long
}

make_downloadable_table <- function(x) {
  if (is.null(x)) {
    return(data.frame())
  }

  if (is.vector(x) && !is.list(x)) {
    return(data.frame(
      name = names(x),
      value = as.vector(x),
      stringsAsFactors = FALSE
    ))
  }

  as.data.frame(x, stringsAsFactors = FALSE)
}

infer_metadata_from_data_wide <- function(data_wide) {
  ids <- setdiff(names(data_wide)[vapply(data_wide, is.numeric, logical(1))],
                 c("UniqueID", "Protein.ID", "Gene.Name", "Confidence", "SVM_confidence"))
  # Only this explicit convention is accepted; never invent replicate/fraction values.
  rx <- "^(.+)_R([0-9]+)_F(.+)$"
  if (!length(ids) || any(!grepl(rx, ids)))
    stop("Provide MetaData with sampleid, Treatments, Replicate and Fraction, or name every sample Condition_R1_Ffraction.", call. = FALSE)
  data.frame(sampleid = ids, Treatments = sub(rx, "\\1", ids),
    Replicate = sub(rx, "\\2", ids), Fraction = sub(rx, "\\3", ids), row.names = ids)
}


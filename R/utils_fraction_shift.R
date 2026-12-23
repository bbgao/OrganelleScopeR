# =============================================================================
# File: R/utils_fraction_shift.R
# Project: OrganelleScopeR
# Version: 1.0.0
# Date: 2026-12-23
# Author: Benbo Gao <gaobenbo@gmail.com>
# Organization: Biomedical Research Center of Sir Run Run Shaw Hospital,
#   Zhejiang University School of Medicine, Hangzhou 310016
# Copyright (c) 2026 Benbo Gao. Licensed under the MIT License.
# Purpose: Fraction shift calculation utilities.
# =============================================================================

get_mouse_mito_markers <- function() {
  list(
    Outer_membrane = c("Tomm20", "Tomm22", "Tomm40", "Vdac1", "Vdac2", "Vdac3", "Mfn1", "Mfn2", "Fis1", "Mff"),
    Inner_membrane = c("Timm23", "Timm17a", "Timm17b", "Timm44", "Slc25a4", "Slc25a5", "Slc25a11", "Letm1", "Opa1"),
    Matrix = c("Cs", "Mdh2", "Idh3a", "Idh3b", "Idh3g", "Aco2", "Fh", "Suclg1", "Hspd1", "Hspa9", "Lonp1", "Clpp"),
    OXPHOS_CI = c("Ndufs1", "Ndufs2", "Ndufs3", "Ndufs5", "Ndufs6", "Ndufs8", "Ndufv1", "Ndufv2", "Ndufa9", "Ndufb8"),
    OXPHOS_CII = c("Sdha", "Sdhb", "Sdhc", "Sdhd"),
    OXPHOS_CIII = c("Uqcrc1", "Uqcrc2", "Cyc1", "Uqcrfs1", "Uqcrb"),
    OXPHOS_CIV = c("Cox4i1", "Cox5a", "Cox5b", "Cox6a1", "Cox6b1", "Cox7a2", "Cox8a", "mt-Co1", "mt-Co2", "mt-Co3"),
    OXPHOS_CV = c("Atp5f1a", "Atp5f1b", "Atp5f1c", "Atp5f1d", "Atp5po", "Atp5pb", "Atp5mc1", "Atp5mc2", "Atp5mc3"),
    Cristae_MICOS = c("Immt", "Chchd3", "Chchd6", "Apoo", "Apool", "Opa1"),
    Intermembrane_space = c("Cycs", "Diablo", "Aifm1", "Htra2", "Chchd3", "Chchd6"),
    Mito_ribosome_translation = c("Mrpl12", "Mrpl13", "Mrpl44", "Mrps22", "Mrps27", "Tufm", "Tsfm", "Gfm1"),
    Mitochondrial_DNA_nucleoid = c("Tfam", "Polg", "Ssbp1", "Twnk"),
    FAO = c("Cpt1b", "Cpt2", "Acadvl", "Acadm", "Hadha", "Hadhb", "Echs1", "Etfa", "Etfb", "Etfdh"),
    Fission_fusion = c("Dnm1l", "Mff", "Fis1", "Mief1", "Mief2", "Mfn1", "Mfn2", "Opa1"),
    Mitophagy_QC = c("Pink1", "Prkn", "Bnip3", "Bnip3l", "Fundc1", "Sqstm1", "Optn", "Calcoco2", "Lonp1", "Clpp"),
    MAM_ER_mito_contact = c("Mfn2", "Vdac1", "Hspa9", "Itpr1", "Itpr2", "Itpr3", "Pacs2", "Pdzd8", "Acsl4")
  )
}

make_mito_marker_table <- function(mito_markers = get_mouse_mito_markers()) {
  tibble::tibble(
    Gene.Name = unlist(mito_markers, use.names = FALSE),
    Mito_component = rep(names(mito_markers), lengths(mito_markers))
  ) |>
    dplyr::distinct(Gene.Name, Mito_component)
}

compute_fraction_shift <- function(exprs_mat, pheno_df, feature_df,
                               treatment_col = "Treatments", fraction_col = "Fraction",
                               control_label = "Control", treated_label = "Treatment",
                               fraction_a = "3K", fraction_b = "6K", gene_col = "Gene.Name",
                               organelle_col = "final_location", organelle = "Mitochondrion",
                               marker_table = NULL) {
  pd <- validate_design(exprs_mat, pheno_df, treatment_col, fraction_col,
                         control_label = control_label, treated_label = treated_label)
  fd <- align_metadata(feature_df, rownames(exprs_mat), "UniqueID")
  if (identical(as.character(fraction_a), as.character(fraction_b))) stop("Choose two different fractions.", call. = FALSE)
  av <- make_condition_average(exprs_mat, pd, treatment_col, fraction_col)
  ctrl <- av[[control_label]]; trt <- av[[treated_label]]
  cols <- paste0("F", c(fraction_a, fraction_b))
  if (!all(cols %in% intersect(colnames(ctrl), colnames(trt)))) stop("Both selected fractions must exist in both conditions.", call. = FALSE)
  if (is.null(marker_table)) {
    if (!organelle_col %in% names(fd)) stop("Localization column not found.", call. = FALSE)
    ids <- fd$UniqueID[!is.na(fd[[organelle_col]]) & fd[[organelle_col]] %in% organelle]
    membership <- data.frame(UniqueID = ids, Component = rep(organelle, length.out = length(ids)))
  } else {
    if (!all(c("gene", "component") %in% names(marker_table))) stop("Marker table requires gene and component columns.", call. = FALSE)
    if (!gene_col %in% names(fd)) stop("Gene column not found.", call. = FALSE)
    m <- unique(marker_table[, c("gene", "component")])
    m <- m[complete.cases(m) & nzchar(as.character(m$gene)) & nzchar(as.character(m$component)), , drop = FALSE]
    membership <- merge(data.frame(UniqueID = fd$UniqueID, gene = fd[[gene_col]]), m, by = "gene")
    membership <- unique(data.frame(UniqueID = membership$UniqueID, Component = membership$component))
    ids <- unique(membership$UniqueID)
  }
  if (!length(ids)) stop("No proteins match the selected annotation or marker set.", call. = FALSE)
  # Compare peaks only over fractions measured in both conditions; ties remain unassigned.
  shared <- intersect(colnames(ctrl), colnames(trt))
  peak <- function(x) {
    if (any(!is.finite(x))) return(NA_character_)
    best <- which(abs(x - max(x)) < 1e-10)
    if (length(best) == 1) sub("^F", "", names(x)[best]) else NA_character_
  }
  pc <- apply(ctrl[ids, shared, drop = FALSE], 1, peak)
  pt <- apply(trt[ids, shared, drop = FALSE], 1, peak)
  cscore <- ctrl[ids, cols[1]] - ctrl[ids, cols[2]]
  tscore <- trt[ids, cols[1]] - trt[ids, cols[2]]
  scores <- data.frame(UniqueID = ids, Gene.Name = fd[ids, gene_col],
    Control_score = cscore, Treatment_score = tscore, Delta_shift = tscore - cscore,
    Control_peak = pc, Treatment_peak = pt, Peak_B_to_A = !is.na(pc) & !is.na(pt) & pc == fraction_b & pt == fraction_a,
    row.names = NULL)
  scores <- scores[order(-scores$Delta_shift, na.last = TRUE), , drop = FALSE]
  expanded <- merge(scores, membership, by = "UniqueID")
  summary <- expanded |>
    dplyr::group_by(.data$Component) |>
    dplyr::summarise(N_proteins = dplyr::n_distinct(.data$UniqueID),
      N_complete = sum(is.finite(.data$Delta_shift)),
      Median_shift = stats::median(.data$Delta_shift, na.rm = TRUE),
      N_peak_B_to_A = sum(.data$Peak_B_to_A), .groups = "drop")
  list(protein_scores = scores, shift_score = expanded, component_summary = summary,
       strong_candidates = expanded[is.finite(expanded$Delta_shift) & expanded$Delta_shift > 0, , drop = FALSE],
       peak_wide = scores, settings = list(control = control_label, treatment = treated_label,
       fraction_a = fraction_a, fraction_b = fraction_b, organelle = organelle,
       score = "Treatment(A-B) - Control(A-B)", inference = "Descriptive; no biological-replicate test"))
}

plot_component_shift <- function(shift_score) {
  ggplot2::ggplot(shift_score, ggplot2::aes(x = .data$Component, y = .data$Delta_shift)) +
    ggplot2::geom_hline(yintercept = 0, linetype = 2) +
    ggplot2::geom_boxplot(outlier.shape = NA) + ggplot2::geom_point(position = ggplot2::position_jitter(width = 0.1, seed = 1701), alpha = 0.6) +
    ggplot2::coord_flip() + ggplot2::theme_bw() +
    ggplot2::labs(x = "Component", y = "Treatment(A-B) - Control(A-B)", title = "Fraction-pair shift")
}

plot_top_fraction_shift <- function(shift_score, top_n = 25) {
  d <- shift_score[is.finite(shift_score$Delta_shift), , drop = FALSE]
  d <- d[!duplicated(d$UniqueID), , drop = FALSE]
  d <- head(d[order(-d$Delta_shift), , drop = FALSE], top_n)
  d$Label <- factor(paste0(d$Gene.Name, " [", d$UniqueID, "]"), levels = rev(paste0(d$Gene.Name, " [", d$UniqueID, "]")))
  ggplot2::ggplot(d, ggplot2::aes(x = .data$Delta_shift, y = .data$Label)) +
    ggplot2::geom_col(fill = "#3978a8") + ggplot2::theme_bw() +
    ggplot2::labs(x = "Treatment(A-B) - Control(A-B)", y = NULL, title = "Protein fraction-pair shifts")
}

plot_peak_transition_sankey <- function(peak_wide, control_label = "Control", treated_label = "Treatment") {
  d <- unique(peak_wide[, c("UniqueID", "Control_peak", "Treatment_peak")])
  d <- d[complete.cases(d), , drop = FALSE]
  if (!nrow(d)) stop("No unambiguous peak transitions.", call. = FALSE)
  d$Control <- paste0(control_label, ": ", d$Control_peak)
  d$Treatment <- paste0(treated_label, ": ", d$Treatment_peak)
  plot_transition_sankey(d)
}


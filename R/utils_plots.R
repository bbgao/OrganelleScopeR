# =============================================================================
# File: R/utils_plots.R
# Project: OrganelleScopeR
# Version: 1.0.0
# Date: 2026-12-23
# Author: Benbo Gao <gaobenbo@gmail.com>
# Organization: Biomedical Research Center of Sir Run Run Shaw Hospital,
#   Zhejiang University School of Medicine, Hangzhou 310016
# Copyright (c) 2026 Benbo Gao. Licensed under the MIT License.
# Purpose: Visualization functions for organelle proteomics.
# =============================================================================

make_ordered_fraction_factor <- function(x) {
  if (is.factor(x)) return(factor(as.character(x), levels = levels(x), ordered = TRUE))
  chars <- as.character(x)
  vals <- unique(chars[!is.na(chars)])
  nums <- suppressWarnings(as.numeric(sub("[Kk]$", "", sub("^[Ff]", "", vals))))
  if (length(vals) && all(is.finite(nums))) vals <- vals[order(nums)]
  factor(chars, levels = vals, ordered = TRUE)
}

make_profile_exprs_long_for_plot <- function(exprs_mat,
	pheno_df,
	feature_df,
	fraction_col = "Fraction",
treatment_col = "Treatments") {
	common_samples <- intersect(colnames(exprs_mat), rownames(pheno_df))

	shiny::validate(
		shiny::need(length(common_samples) > 0, "No matching samples between exprs_mat columns and pheno_df row names.")
	)

	exprs_use <- exprs_mat[, common_samples, drop = FALSE]
	pheno_use <- as.data.frame(pheno_df[common_samples, , drop = FALSE], stringsAsFactors = FALSE)
	feature_use <- align_metadata(feature_df, rownames(exprs_use), "UniqueID")
	if (!"Gene.Name" %in% names(feature_use)) feature_use$Gene.Name <- NA_character_
	if (!"Protein.ID" %in% names(feature_use)) feature_use$Protein.ID <- feature_use$UniqueID

	pheno_use$.sample_key <- rownames(pheno_use)

	if ("sampleid" %in% colnames(pheno_use)) {
		pheno_use$sampleid_original <- pheno_use$sampleid
		pheno_use$sampleid <- NULL
	}

	exprs_df <- as.data.frame(exprs_use, stringsAsFactors = FALSE)
	exprs_df$UniqueID <- rownames(exprs_df)

	exprs_long <- tidyr::pivot_longer(
		exprs_df,
		cols = dplyr::all_of(common_samples),
		names_to = "sampleid",
		values_to = "NormIntensity"
	)

	feature_use$UniqueID <- rownames(feature_use)

	exprs_long <- dplyr::left_join(
		exprs_long,
		feature_use,
		by = "UniqueID"
	)

	exprs_long <- dplyr::left_join(
		exprs_long,
		pheno_use,
		by = c("sampleid" = ".sample_key")
	)

	shiny::validate(
		shiny::need(fraction_col %in% colnames(exprs_long), paste0("Fraction column not found: ", fraction_col)),
		shiny::need(treatment_col %in% colnames(exprs_long), paste0("Treatment column not found: ", treatment_col))
	)

	exprs_long <- exprs_long |>
	dplyr::mutate(
		FractionFactor = make_ordered_fraction_factor(.data[[fraction_col]]),
		TreatmentValue = as.character(.data[[treatment_col]]),
		ReplicateValue = if ("Replicate" %in% names(exprs_long)) as.character(.data$Replicate) else "1",
		GeneLabel = dplyr::case_when(
			"Gene.Name" %in% colnames(exprs_long) & !is.na(.data$Gene.Name) & .data$Gene.Name != "" ~ as.character(.data$Gene.Name),
			"Protein.ID" %in% colnames(exprs_long) & !is.na(.data$Protein.ID) & .data$Protein.ID != "" ~ as.character(.data$Protein.ID),
			TRUE ~ as.character(.data$UniqueID)
		)
	)

	exprs_long
}

organelle_palette <- function(values = NULL) {
	base_cols <- c(
		Mitochondrion = "#D55E00",
		ER = "#0072B2",
		Nucleus = "#CC79A7",
		Cytosol = "#009E73",
		Plasma_membrane = "#56B4E9",
		Golgi = "#E69F00",
		Lysosome = "#7F3C8D",
		Endosome = "#11A579",
		Ribosome = "#3969AC",
		Proteasome = "#F2B701",
		Cytoskeleton = "#E73F74",
		Extracellular = "#80BA5A",
		ECM = "#A5AA99",
		Large_complex = "#8C6D31",
		Peroxisome = "#E17C05",
		Unknown = "#BDBDBD",
		Unassigned = "#BDBDBD"
	)

	if (is.null(values)) {
		return(base_cols)
	}

	values <- unique(as.character(values))
	missing <- setdiff(values, names(base_cols))

	if (length(missing) > 0) {
		extra <- grDevices::hcl.colors(length(missing), palette = "Dark 3")
		names(extra) <- missing
		base_cols <- c(base_cols, extra)
	}

	base_cols[values]
}

plot_localization_bar <- function(feature_df,
	organelle_col = "final_location",
source_col = "final_source") {
	shiny::validate(
		shiny::need(organelle_col %in% colnames(feature_df), paste0("Column not found: ", organelle_col)),
		shiny::need(source_col %in% colnames(feature_df), paste0("Column not found: ", source_col))
	)

	plot_df <- feature_df |>
	dplyr::filter(
		!is.na(.data[[organelle_col]]),
		.data[[organelle_col]] != ""
	) |>
	dplyr::transmute(
		location = .data[[organelle_col]],
		source = .data[[source_col]]
	) |>
	dplyr::count(.data$location, .data$source, name = "n")

	ggplot2::ggplot(
		plot_df,
		ggplot2::aes(
			x = stats::reorder(.data$location, .data$n),
			y = .data$n,
			fill = .data$source
		)
	) +
	ggplot2::geom_col(color = "grey30", linewidth = 0.2) +
	ggplot2::coord_flip() +
	ggplot2::theme_bw(base_size = 13) +
	ggplot2::labs(
		x = "Final location",
		y = "Number of proteins",
		fill = "Source",
		title = "Final protein localization"
	)
}

plot_svm_confidence <- function(feature_df,
	organelle_col = "SVM_location",
confidence_col = "SVM_confidence") {
	shiny::validate(
		shiny::need(
			all(c(organelle_col, confidence_col) %in% colnames(feature_df)),
			"SVM_location and SVM_confidence columns are not available."
		)
	)

	plot_df <- feature_df |>
	dplyr::filter(
		!is.na(.data[[organelle_col]]),
		!is.na(.data[[confidence_col]])
	)

	ggplot2::ggplot(
		plot_df,
		ggplot2::aes(
			x = stats::reorder(.data[[organelle_col]], .data[[confidence_col]], stats::median),
			y = .data[[confidence_col]],
			fill = .data[[organelle_col]]
		)
	) +
	ggplot2::geom_violin(trim = FALSE, alpha = 0.75) +
	ggplot2::geom_boxplot(width = 0.14, outlier.shape = NA, fill = "white") +
	ggplot2::coord_flip() +
	ggplot2::theme_bw(base_size = 13) +
	ggplot2::theme(legend.position = "none") +
	ggplot2::labs(
		x = "Predicted organelle",
		y = "SVM confidence",
		title = "SVM prediction confidence"
	)
}

plot_organelle_profile_gg <- function(exprs_mat,
	pheno_df,
	feature_df,
	organelle,
	organelle_col = "final_location",
	treatment_col = "Treatments",
	fraction_col = "Fraction",
	plot_all = TRUE,
	plot_mean = TRUE,
combine_conditions = FALSE) {
	shiny::validate(
		shiny::need(organelle_col %in% colnames(feature_df), paste0("Column not found: ", organelle_col))
	)

	keep_ids <- rownames(feature_df)[
	!is.na(feature_df[[organelle_col]]) &
	as.character(feature_df[[organelle_col]]) == as.character(organelle)
	]

	keep_ids <- intersect(keep_ids, rownames(exprs_mat))

	shiny::validate(shiny::need(length(keep_ids) > 0, "No proteins found for this organelle."))

	exprs_long <- make_profile_exprs_long_for_plot(
		exprs_mat = exprs_mat[keep_ids, , drop = FALSE],
		pheno_df = pheno_df,
		feature_df = feature_df[keep_ids, , drop = FALSE],
		fraction_col = fraction_col,
		treatment_col = treatment_col
	) |>
	dplyr::mutate(
		Tooltip = paste0(
			"Protein: ", .data$GeneLabel,
			"<br>UniqueID: ", .data$UniqueID,
			"<br>Fraction: ", .data[[fraction_col]],
			"<br>Treatment: ", .data$TreatmentValue,
			"<br>Intensity: ", signif(.data$NormIntensity, 4)
		)
	)

	p <- ggplot2::ggplot(
		exprs_long,
		ggplot2::aes(x = .data$FractionFactor, y = .data$NormIntensity)
	)

	if (isTRUE(plot_all)) {
		if (isTRUE(combine_conditions)) {
			p <- p +
			ggplot2::geom_line(
				ggplot2::aes(
					group = interaction(.data$UniqueID, .data$TreatmentValue, .data$ReplicateValue),
					color = .data$TreatmentValue
				),
				alpha = 0.10,
				linewidth = 0.25
			)
		} else {
			p <- p +
			ggplot2::geom_line(
				ggplot2::aes(
					group = interaction(.data$UniqueID, .data$TreatmentValue, .data$ReplicateValue)
				),
				alpha = 0.08,
				color = "grey40",
				linewidth = 0.25
			)
		}
	}

	if (isTRUE(plot_mean)) {
		p <- p +
		ggplot2::stat_summary(
			ggplot2::aes(group = .data$TreatmentValue, color = .data$TreatmentValue),
			fun = mean,
			geom = "line",
			linewidth = 1.2
		) +
		ggplot2::stat_summary(
			ggplot2::aes(group = .data$TreatmentValue, color = .data$TreatmentValue),
			fun = mean,
			geom = "point",
			size = 2
		)
	}

	if (!isTRUE(combine_conditions)) {
		p <- p + ggplot2::facet_wrap(~ TreatmentValue)
	}

	p +
	ggplot2::scale_x_discrete(drop = FALSE) +
	ggplot2::theme_bw(base_size = 13) +
	ggplot2::labs(
		x = "Fraction",
		y = "Normalized intensity",
		title = paste0(organelle, " fractionation profile"),
		color = treatment_col
	)
}

plotOrganelle_marker_profiles <- function(
	exprs_mat,
	feature_df,
	pheno_df,
	markers,
	organelle_name = "Organelle",
	protein_col = "Gene.Name",
	treatment_col = "Treatments",
	fraction_col = "Fraction",
	plot_replicates = FALSE,
	plot_mean = TRUE,
	treatment_colors = NULL,
	marker_lty = NULL,
	alpha_replicates = 0.15,
	replicate_lwd = 0.8,
	mean_lwd = 2.5,
	ylim = NULL,
	ylim_quantile = NULL,
	main = NULL,
legend_cex = 0.8) {

	# This function is used by Protein Explorer with user-pasted marker lists.
	# Do not stop the whole Shiny app when no pasted IDs match; draw a clear
	# message in the plot area and return the missing markers to the status box.

	exprs_mat <- as.matrix(exprs_mat)
	feature_df <- as.data.frame(feature_df, stringsAsFactors = FALSE)
	pheno_df <- as.data.frame(pheno_df, stringsAsFactors = FALSE)

	if (is.null(markers) || length(markers) == 0) {
		markers <- character(0)
	}
	markers <- unique(trimws(as.character(markers)))
	markers <- markers[!is.na(markers) & markers != ""]

	common_samples <- intersect(colnames(exprs_mat), rownames(pheno_df))
	if (length(common_samples) == 0 && "sampleid" %in% colnames(pheno_df)) {
		rownames(pheno_df) <- as.character(pheno_df$sampleid)
		common_samples <- intersect(colnames(exprs_mat), rownames(pheno_df))
	}

	if (length(common_samples) == 0) {
		graphics::plot.new()
		graphics::text(
			0.5,
			0.5,
			"No sample IDs overlap between exprs_mat columns and pheno_df row names/sampleid.",
			cex = 1.1
		)
		return(invisible(list(found_markers = character(0), missing_markers = markers)))
	}

	exprs_mat <- exprs_mat[, common_samples, drop = FALSE]
	pheno_df <- pheno_df[common_samples, , drop = FALSE]

	if (!treatment_col %in% colnames(pheno_df)) {
		graphics::plot.new()
		graphics::text(0.5, 0.5, paste0("Treatment column not found: ", treatment_col), cex = 1.1)
		return(invisible(list(found_markers = character(0), missing_markers = markers)))
	}

	if (!fraction_col %in% colnames(pheno_df)) {
		graphics::plot.new()
		graphics::text(0.5, 0.5, paste0("Fraction column not found: ", fraction_col), cex = 1.1)
		return(invisible(list(found_markers = character(0), missing_markers = markers)))
	}

	fractions <- levels(make_ordered_fraction_factor(pheno_df[[fraction_col]]))
	pheno_df[[fraction_col]] <- as.character(pheno_df[[fraction_col]])
	if (length(fractions) == 0) {
		graphics::plot.new()
		graphics::text(0.5, 0.5, "No valid fraction values were found.", cex = 1.1)
		return(invisible(list(found_markers = character(0), missing_markers = markers)))
	}

	xvals <- seq_along(fractions)
	treatments <- unique(as.character(pheno_df[[treatment_col]]))
	treatments <- treatments[!is.na(treatments) & treatments != ""]

	# Build robust marker map. Match case-insensitively against UniqueID,
	# rownames(exprs_mat), rownames(feature_df), selected protein_col, Gene.Name,
	# Gene.names, Protein.ID, ProteinID, Gene, SYMBOL, and gene_symbol.
	if (!"UniqueID" %in% colnames(feature_df)) {
		feature_df$UniqueID <- rownames(feature_df)
	}

	normalize_key <- function(x) {
		tolower(trimws(as.character(x)))
	}

	resolve_marker <- function(marker) {
		marker_key <- normalize_key(marker)

		rn_expr <- rownames(exprs_mat)
		hit <- which(normalize_key(rn_expr) == marker_key)
		if (length(hit) > 0) {
			return(list(index = hit[1], label = rn_expr[hit[1]], matched_by = "exprs rowname"))
		}

		candidate_cols <- unique(c(
				protein_col,
				"UniqueID",
				"Gene.Name",
				"Gene.names",
				"Gene",
				"SYMBOL",
				"gene_symbol",
				"Protein.ID",
				"ProteinID",
				"Protein"
		))
		candidate_cols <- candidate_cols[candidate_cols %in% colnames(feature_df)]

		for (cc in candidate_cols) {
			vals <- feature_df[[cc]]
			hit <- which(normalize_key(vals) == marker_key)
			if (length(hit) > 0) {
				uid <- as.character(feature_df$UniqueID[hit[1]])
				if (!is.na(uid) && uid != "") {
					expr_hit <- which(normalize_key(rownames(exprs_mat)) == normalize_key(uid))
					if (length(expr_hit) > 0) {
						display_label <- as.character(feature_df[[cc]][hit[1]])
						if (is.na(display_label) || display_label == "") display_label <- uid
						return(list(index = expr_hit[1], label = display_label, matched_by = cc))
					}
				}


			}
		}

		NULL
	}

	matches <- lapply(markers, resolve_marker)
	found_i <- which(!vapply(matches, is.null, logical(1)))

	found_markers <- markers[found_i]
	marker_idx <- vapply(matches[found_i], function(x) x$index, integer(1))
	marker_labels <- vapply(matches[found_i], function(x) x$label, character(1))
	marker_labels[is.na(marker_labels) | marker_labels == ""] <- found_markers[is.na(marker_labels) | marker_labels == ""]
	marker_labels <- make.unique(marker_labels)

	missing_markers <- setdiff(markers, found_markers)

	if (length(found_markers) == 0) {
		graphics::plot.new()
		msg <- paste0(
			"None of the pasted marker proteins were found.\n\n",
			"Checked rownames(exprs_mat), UniqueID, Gene.Name/Gene.names, Protein.ID, and the selected label column.\n",
			"Please verify gene symbols/protein IDs and capitalization/spelling in feature_df."
		)
		graphics::text(0.5, 0.55, msg, cex = 1.05)
		if (length(markers) > 0) {
			shown <- paste(utils::head(markers, 20), collapse = ", ")
			if (length(markers) > 20) shown <- paste0(shown, ", ...")
			graphics::text(0.5, 0.25, paste0("Input markers: ", shown), cex = 0.85)
		}
		return(invisible(list(found_markers = character(0), missing_markers = markers)))
	}

	if (is.null(marker_lty)) {
		marker_lty <- seq_along(found_markers)
		names(marker_lty) <- marker_labels
	} else {
		names(marker_lty) <- marker_labels
	}

	marker_expr <- exprs_mat[marker_idx, , drop = FALSE]

	if (!is.null(ylim)) {
		final_ylim <- ylim
		} else if (!is.null(ylim_quantile)) {
		lower_q <- (1 - ylim_quantile) / 2
		upper_q <- 1 - lower_q
		final_ylim <- stats::quantile(as.numeric(marker_expr), probs = c(lower_q, upper_q), na.rm = TRUE)
	} else {
		final_ylim <- range(as.numeric(marker_expr), na.rm = TRUE)
	}

	if (!all(is.finite(final_ylim)) || diff(final_ylim) == 0) {
		center <- ifelse(any(is.finite(as.numeric(marker_expr))), stats::median(as.numeric(marker_expr), na.rm = TRUE), 0)
		final_ylim <- c(center - 1, center + 1)
	}

	if (is.null(main)) {
		main <- paste0(organelle_name, " marker protein profiles")
	}

	old_par <- graphics::par(no.readonly = TRUE)
	on.exit(graphics::par(old_par))

	graphics::par(mar = c(7, 4, 4, 2) + 0.1, xpd = NA)
	graphics::plot(
		xvals,
		rep(NA, length(xvals)),
		type = "n",
		ylim = final_ylim,
		xaxt = "n",
		xlab = "Fraction",
		ylab = "Normalized intensity",
		main = main
	)
	graphics::axis(1, at = xvals, labels = fractions)

	fallback_cols <- grDevices::hcl.colors(max(length(treatments), 1), palette = "Dark 3")
	names(fallback_cols) <- treatments
	if (is.null(treatment_colors)) treatment_colors <- fallback_cols

	for (marker_i in seq_along(found_markers)) {
		marker_label <- marker_labels[marker_i]
		protein_idx <- marker_idx[marker_i]
		protein_expr <- exprs_mat[protein_idx, , drop = FALSE]

		for (trt in treatments) {
			trt_samples <- rownames(pheno_df[as.character(pheno_df[[treatment_col]]) == trt, , drop = FALSE])
			trt_pheno <- pheno_df[trt_samples, , drop = FALSE]

			if (!"Replicate" %in% names(trt_pheno)) {
        if (plot_replicates) stop("Replicate metadata is required for replicate traces.", call. = FALSE)
        trt_pheno$Replicate <- "mean"
      }
      reps <- unique(as.character(trt_pheno$Replicate))
      replicate_profiles <- matrix(NA_real_, nrow = length(reps), ncol = length(fractions))
      for (ri in seq_along(reps)) for (fi in seq_along(fractions)) {
        ids <- rownames(trt_pheno)[as.character(trt_pheno$Replicate) == reps[ri] & trt_pheno[[fraction_col]] == fractions[fi]]
        if (length(ids)) replicate_profiles[ri, fi] <- mean(protein_expr[1, ids], na.rm = TRUE)
      }

			trt_col <- treatment_colors[trt]
			if (length(trt_col) == 0 || is.na(trt_col)) {
				trt_col <- fallback_cols[trt]
			}

			if (plot_replicates) {
				graphics::matlines(
					x = xvals,
					y = t(replicate_profiles),
					col = grDevices::adjustcolor(trt_col, alpha.f = alpha_replicates),
					lty = marker_lty[marker_label],
					lwd = replicate_lwd
				)
			}

			if (plot_mean) {
				mean_profile <- colMeans(replicate_profiles, na.rm = TRUE)
				graphics::lines(
					xvals,
					mean_profile,
					type = "b",
					lwd = mean_lwd,
					col = trt_col,
					lty = marker_lty[marker_label],
					pch = marker_i
				)
			}
		}
	}

	active_treatment_colors <- treatment_colors[treatments]
	missing_color <- is.na(active_treatment_colors)
	if (any(missing_color)) {
		active_treatment_colors[missing_color] <- fallback_cols[names(active_treatment_colors)[missing_color]]
	}

	usr <- graphics::par("usr")
	x_right <- usr[2]
	y_top <- usr[4]

	graphics::legend(
		x = x_right,
		y = y_top,
		legend = marker_labels,
		title = "Protein",
		col = "#3B6EA8",
		lty = marker_lty[marker_labels],
		lwd = mean_lwd,
		pch = seq_along(marker_labels),
		ncol = ifelse(length(marker_labels) > 8, 2, 1),
		cex = legend_cex,
		bty = "n",
		xjust = 1,
		yjust = 1
	)

	graphics::legend(
		x = x_right,
		y = y_top - 0.3 * diff(usr[3:4]),
		legend = treatments,
		title = "Group",
		col = active_treatment_colors,
		lty = 1,
		lwd = mean_lwd,
		pch = 16,
		horiz = TRUE,
		cex = legend_cex,
		bty = "n",
		xjust = 1,
		yjust = 1
	)

	invisible(list(
			found_markers = found_markers,
			found_labels = marker_labels,
			missing_markers = missing_markers
	))
}

plot_protein_profile_gg <- function(exprs_mat,
	pheno_df,
	feature_df,
	protein,
	protein_col = "Gene.Name",
	treatment_col = "Treatments",
fraction_col = "Fraction") {
	if (protein %in% rownames(exprs_mat)) {
		protein_id <- protein
		} else if (protein_col %in% colnames(feature_df)) {
		hits <- rownames(feature_df)[as.character(feature_df[[protein_col]]) == as.character(protein)]
		protein_id <- hits[1]
	} else {
		protein_id <- NA_character_
	}

	shiny::validate(
		shiny::need(
			!is.na(protein_id) && protein_id %in% rownames(exprs_mat),
			"Protein not found."
		)
	)

	exprs_long <- make_profile_exprs_long_for_plot(
		exprs_mat = exprs_mat[protein_id, , drop = FALSE],
		pheno_df = pheno_df,
		feature_df = feature_df[protein_id, , drop = FALSE],
		fraction_col = fraction_col,
		treatment_col = treatment_col
	)

	shiny::validate(
		shiny::need("FractionFactor" %in% colnames(exprs_long), "FractionFactor was not created.")
	)

	label <- unique(exprs_long$GeneLabel)[1]

	exprs_long <- exprs_long |>
	dplyr::mutate(
		Tooltip = paste0(
			"Protein: ", label,
			"<br>UniqueID: ", .data$UniqueID,
			"<br>Sample: ", .data$sampleid,
			"<br>Fraction: ", .data[[fraction_col]],
			"<br>Treatment: ", .data$TreatmentValue,
			"<br>Intensity: ", signif(.data$NormIntensity, 4)
		)
	)

	ggplot2::ggplot(
		exprs_long,
		ggplot2::aes(
			x = .data$FractionFactor,
			y = .data$NormIntensity,
			color = .data$TreatmentValue,
			text = .data$Tooltip
		)
	) +
	ggplot2::geom_point(size = 2, alpha = 0.75) +
	ggplot2::stat_summary(
		ggplot2::aes(group = .data$TreatmentValue),
		fun = mean,
		geom = "line",
		linewidth = 1.1
	) +
	ggplot2::stat_summary(
		ggplot2::aes(group = .data$TreatmentValue),
		fun = mean,
		geom = "point",
		size = 3
	) +
	ggplot2::scale_x_discrete(drop = FALSE) +
	ggplot2::theme_bw(base_size = 13) +
	ggplot2::labs(
		x = "Fraction",
		y = "Normalized intensity",
		color = treatment_col,
		title = paste0("Protein profile: ", label)
	)
}

plot_spatial_map_gg <- function(exprs_mat,
	pheno_df,
	feature_df,
	organelle_col = "final_location",
	treatment_col = "Treatments",
	fraction_col = "Fraction",
	method = "PCA",
	highlight_organelles = NULL,
show_vectors = TRUE) {
	avg_list <- make_condition_average(
		exprs_mat = exprs_mat,
		pheno_df = pheno_df,
		treatment_col = treatment_col,
		fraction_col = fraction_col
	)

	combined_mat <- do.call(cbind, avg_list)
	feature_df <- as.data.frame(feature_df, stringsAsFactors = FALSE)
	if (!"UniqueID" %in% colnames(feature_df)) feature_df$UniqueID <- rownames(feature_df)
	rownames(feature_df) <- feature_df$UniqueID

	groups <- as.character(feature_df[rownames(combined_mat), organelle_col])
	groups[is.na(groups) | groups == ""] <- "Unassigned"

	# LDA is supervised; remove classes with fewer than two proteins before fitting.
	if (toupper(method) == "LDA") {
		class_counts <- table(groups)
		keep <- groups %in% names(class_counts)[class_counts >= 2] & is_valid_location(groups)
		shiny::validate(shiny::need(sum(keep) > 5, "LDA needs at least two valid organelle classes with at least two proteins each."))
		combined_mat <- combined_mat[keep, , drop = FALSE]
		groups <- groups[keep]
	}

	red <- run_dimred(
		mat = combined_mat,
		method = method,
		groups = groups
	)

	coords <- as.data.frame(red$coords)
	if (!all(c("Dim1", "Dim2") %in% colnames(coords))) {
		colnames(coords)[1:2] <- c("Dim1", "Dim2")
	}

	plot_df <- data.frame(
		UniqueID = rownames(coords),
		Dim1 = coords$Dim1,
		Dim2 = coords$Dim2,
		Organelle = as.character(feature_df[rownames(coords), organelle_col]),
		GeneLabel = if ("Gene.Name" %in% colnames(feature_df)) as.character(feature_df[rownames(coords), "Gene.Name"]) else rownames(coords),
		stringsAsFactors = FALSE
	)

	plot_df$Organelle[is.na(plot_df$Organelle) | plot_df$Organelle == ""] <- "Unassigned"

	if (is.null(highlight_organelles) || length(highlight_organelles) == 0) {
		highlight_organelles <- sort(unique(plot_df$Organelle))
	}

	plot_df$Highlight <- plot_df$Organelle %in% highlight_organelles
	plot_df$Tooltip <- paste0(
		plot_df$GeneLabel,
		"<br>UniqueID: ", plot_df$UniqueID,
		"<br>", organelle_col, ": ", plot_df$Organelle
	)

	cols <- organelle_palette(unique(plot_df$Organelle))

	p <- ggplot2::ggplot(
		plot_df,
		ggplot2::aes(x = .data$Dim1, y = .data$Dim2, text = .data$Tooltip)
	) +
	ggplot2::geom_point(
		data = plot_df[!plot_df$Highlight, , drop = FALSE],
		color = "grey80",
		alpha = 0.35,
		size = 1.2
	) +
	ggplot2::geom_point(
		data = plot_df[plot_df$Highlight, , drop = FALSE],
		ggplot2::aes(color = .data$Organelle),
		alpha = 0.8,
		size = 1.8
	) +
	ggplot2::scale_color_manual(values = cols, na.value = "grey70") +
	ggplot2::theme_bw(base_size = 13) +
	ggplot2::labs(
		x = red$xlab,
		y = red$ylab,
		color = "Organelle",
		title = paste0(method, " spatial proteomics map")
	)

	if (isTRUE(show_vectors)) {
		cent <- plot_df |>
		dplyr::filter(.data$Highlight) |>
		dplyr::group_by(.data$Organelle) |>
		dplyr::summarise(Dim1 = mean(.data$Dim1, na.rm = TRUE), Dim2 = mean(.data$Dim2, na.rm = TRUE), .groups = "drop")

		p <- p +
		ggplot2::geom_text(
			data = cent,
			ggplot2::aes(x = .data$Dim1, y = .data$Dim2, label = .data$Organelle),
			inherit.aes = FALSE,
			size = 3
		)
	}

	p
}

plot_spatial_map_condition_gg <- function(exprs_mat,
                                          pheno_df,
                                          feature_df,
                                          organelle_col = "final_location",
                                          treatment_col = "Treatments",
                                          fraction_col = "Fraction",
                                          method = "PCA",
                                          highlight_organelles = NULL,
                                          show_vectors = TRUE,
                                          separate_plots = FALSE,
                                          use_alpha = TRUE,
                                          use_size = TRUE,
                                          alpha_min = 0.05,
                                          alpha_max = 0.85,
                                          cex_min = 1.0,
                                          cex_max = 3.0,
                                          point_size = 1.6,
                                          seed = 123) {

  # -----------------------------
  # Prepare annotation table
  # -----------------------------
  feature_df <- as.data.frame(feature_df, stringsAsFactors = FALSE)

  if (!"UniqueID" %in% colnames(feature_df)) {
    feature_df$UniqueID <- rownames(feature_df)
  }

  feature_df$UniqueID <- as.character(feature_df$UniqueID)
  rownames(feature_df) <- feature_df$UniqueID

  shiny::validate(
    shiny::need(organelle_col %in% colnames(feature_df),
                paste0("Column not found in feature_df: ", organelle_col))
  )

  # -----------------------------
  # Average each condition by fraction
  # -----------------------------
  avg_list <- make_condition_average(
    exprs_mat = exprs_mat,
    pheno_df = pheno_df,
    treatment_col = treatment_col,
    fraction_col = fraction_col
  )

  shiny::validate(
    shiny::need(length(avg_list) > 0, "No condition averages could be calculated.")
  )

  treatments <- names(avg_list)

  # -----------------------------
  # Combined matrix for shared coordinates
  # dimensional reduction is run once using all condition-average columns.
  # -----------------------------
  combined_mat <- do.call(cbind, avg_list)

  common_proteins <- intersect(rownames(combined_mat), rownames(feature_df))

  shiny::validate(
    shiny::need(length(common_proteins) > 5,
                "Too few proteins overlap between expression matrix and feature table.")
  )

  combined_mat <- combined_mat[common_proteins, , drop = FALSE]
  feature_use <- feature_df[common_proteins, , drop = FALSE]

  groups <- as.character(feature_use[[organelle_col]])
  groups[is.na(groups) | groups == ""] <- "Unassigned"

  # -----------------------------
  # LDA needs valid classes and at least 3 classes for 2D LD1/LD2 plot
  # -----------------------------
  if (toupper(method) == "LDA") {
    valid_groups <- !is.na(groups) &
      groups != "" &
      !(groups %in% c("Unknown", "Unassigned"))

    class_counts <- table(groups[valid_groups])
    keep_classes <- names(class_counts)[class_counts >= 2]
    keep <- groups %in% keep_classes

    shiny::validate(
      shiny::need(length(unique(groups[keep])) >= 3,
                  "LDA needs at least 3 valid organelle classes with at least 2 proteins each."),
      shiny::need(sum(keep) > 5,
                  "LDA has too few proteins after filtering low-count organelle classes.")
    )

    combined_mat <- combined_mat[keep, , drop = FALSE]
    feature_use <- feature_use[rownames(combined_mat), , drop = FALSE]
    groups <- groups[keep]
  }

  # -----------------------------
  # Dimensional reduction
  # -----------------------------
  red <- run_dimred(
    mat = combined_mat,
    method = method,
    groups = groups,
    seed = seed
  )

  coords <- as.data.frame(red$coords)

  if (!all(c("Dim1", "Dim2") %in% colnames(coords))) {
    colnames(coords)[seq_len(2)] <- c("Dim1", "Dim2")
  }

  coords$UniqueID <- rownames(coords)

  # -----------------------------
  # Base coordinate table
  # -----------------------------
  base_df <- data.frame(
    UniqueID = coords$UniqueID,
    Dim1 = coords$Dim1,
    Dim2 = coords$Dim2,
    Organelle = as.character(feature_use[coords$UniqueID, organelle_col]),
    GeneLabel = if ("Gene.Name" %in% colnames(feature_use)) {
      as.character(feature_use[coords$UniqueID, "Gene.Name"])
    } else {
      coords$UniqueID
    },
    stringsAsFactors = FALSE
  )

  base_df$Organelle[is.na(base_df$Organelle) | base_df$Organelle == ""] <- "Unassigned"
  base_df$GeneLabel[is.na(base_df$GeneLabel) | base_df$GeneLabel == ""] <-
    base_df$UniqueID[is.na(base_df$GeneLabel) | base_df$GeneLabel == ""]

  # -----------------------------
  # Helper for intensity scaling
  # -----------------------------
  scale01 <- function(x) {
    x <- as.numeric(x)

    if (all(!is.finite(x))) {
      return(rep(1, length(x)))
    }

    x_min <- min(x, na.rm = TRUE)
    x_max <- max(x, na.rm = TRUE)

    if (!is.finite(x_min) || !is.finite(x_max) || x_max == x_min) {
      return(rep(1, length(x)))
    }

    (x - x_min) / (x_max - x_min)
  }

  # -----------------------------
  # Build plot data
  # If separate_plots = TRUE, duplicate coordinates for each condition
  # but scale alpha/size using each condition's average intensity.
  # -----------------------------
  make_condition_df <- function(condition_name) {
    condition_mat <- avg_list[[condition_name]]
    condition_mat <- condition_mat[base_df$UniqueID, , drop = FALSE]

    mean_intensity <- rowMeans(condition_mat, na.rm = TRUE)
    intensity_scaled <- scale01(mean_intensity)

    out <- base_df
    out$Condition <- condition_name
    out$MeanIntensity <- mean_intensity
    out$IntensityScaled <- intensity_scaled
    out
  }

  if (isTRUE(separate_plots)) {
    plot_df <- dplyr::bind_rows(
      lapply(treatments, make_condition_df)
    )
  } else {
    mean_intensity <- rowMeans(combined_mat[base_df$UniqueID, , drop = FALSE], na.rm = TRUE)
    intensity_scaled <- scale01(mean_intensity)

    plot_df <- base_df
    plot_df$Condition <- "All conditions"
    plot_df$MeanIntensity <- mean_intensity
    plot_df$IntensityScaled <- intensity_scaled
  }

  # -----------------------------
  # Highlight organelles
  # -----------------------------
  if (is.null(highlight_organelles) || length(highlight_organelles) == 0) {
    highlight_organelles <- sort(unique(plot_df$Organelle))
  }

  highlight_organelles <- as.character(highlight_organelles)
  plot_df$Highlight <- plot_df$Organelle %in% highlight_organelles

  # -----------------------------
  # Alpha and size
  # -----------------------------
  plot_df$PlotAlpha <- if (isTRUE(use_alpha)) {
    alpha_min + plot_df$IntensityScaled * (alpha_max - alpha_min)
  } else {
    alpha_max
  }

  plot_df$PlotSize <- if (isTRUE(use_size)) {
    cex_min + plot_df$IntensityScaled * (cex_max - cex_min)
  } else {
    point_size
  }

  # -----------------------------
  # Tooltip
  # -----------------------------
  plot_df$Tooltip <- paste0(
    plot_df$GeneLabel,
    "<br>UniqueID: ", plot_df$UniqueID,
    "<br>Condition: ", plot_df$Condition,
    "<br>", organelle_col, ": ", plot_df$Organelle,
    "<br>Mean intensity: ", signif(plot_df$MeanIntensity, 4)
  )

  cols <- organelle_palette(unique(plot_df$Organelle))

  # -----------------------------
  # Plot
  # -----------------------------
  p <- ggplot2::ggplot(
    plot_df,
    ggplot2::aes(
      x = .data$Dim1,
      y = .data$Dim2,
      text = .data$Tooltip
    )
  ) +
    ggplot2::geom_point(
      data = plot_df[!plot_df$Highlight, , drop = FALSE],
      ggplot2::aes(
        alpha = .data$PlotAlpha,
        size = .data$PlotSize
      ),
      color = "grey80",
      show.legend = FALSE
    ) +
    ggplot2::geom_point(
      data = plot_df[plot_df$Highlight, , drop = FALSE],
      ggplot2::aes(
        color = .data$Organelle,
        alpha = .data$PlotAlpha,
        size = .data$PlotSize
      ),
      show.legend = TRUE
    ) +
    ggplot2::scale_color_manual(
      values = cols,
      na.value = "grey70"
    ) +
    ggplot2::scale_alpha_identity() +
    ggplot2::scale_size_identity() +
    ggplot2::theme_bw(base_size = 13) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      strip.background = ggplot2::element_rect(fill = "grey95", color = "grey70"),
      strip.text = ggplot2::element_text(face = "bold"),
      legend.position = "right"
    ) +
    ggplot2::labs(
      x = red$xlab,
      y = red$ylab,
      color = organelle_col,
      title = if (isTRUE(separate_plots)) {
        paste0(method, " spatial proteomics map by condition")
      } else {
        paste0(method, " spatial proteomics map")
      }
    )

  if (isTRUE(separate_plots)) {
    p <- p +
      ggplot2::facet_wrap(
        stats::as.formula("~ Condition"),
        nrow = 1
      )
  }

  # -----------------------------
  # Organelle labels
  # -----------------------------
  if (isTRUE(show_vectors)) {
    cent <- plot_df |>
      dplyr::filter(.data$Highlight) |>
      dplyr::group_by(.data$Condition, .data$Organelle) |>
      dplyr::summarise(
        Dim1 = mean(.data$Dim1, na.rm = TRUE),
        Dim2 = mean(.data$Dim2, na.rm = TRUE),
        .groups = "drop"
      )

    p <- p +
      ggplot2::geom_text(
        data = cent,
        ggplot2::aes(
          x = .data$Dim1,
          y = .data$Dim2,
          label = .data$Organelle
        ),
        inherit.aes = FALSE,
        size = 3
      )
  }

  p
}

plot_MR_result <- function(mr_result,
	label_col = "Gene.Name",
	label_hits_only = TRUE,
	m_cutoff = -log10(0.05),
	r_cutoff = 0.6,
	max_overlaps = 100,
top_n = NULL) {
	plot_df <- mr_result

	if (!label_col %in% colnames(plot_df)) {
		label_col <- "UniqueID"
	}

	plot_df$plot_label <- plot_df[[label_col]]
	plot_df$plot_label[is.na(plot_df$plot_label) | plot_df$plot_label == ""] <-
	plot_df$UniqueID[is.na(plot_df$plot_label) | plot_df$plot_label == ""]

	label_df <- if (isTRUE(label_hits_only)) {
		dplyr::filter(plot_df, .data$Hit %in% TRUE)
	} else {
		plot_df
	}

	if (!is.null(top_n) && is.finite(top_n)) {
		label_df <- label_df |>
		dplyr::mutate(
			.rank_score =
			dplyr::coalesce(.data$M_score, 0) +
			dplyr::coalesce(.data$R_score, 0)
		) |>
		dplyr::arrange(dplyr::desc(.data$.rank_score)) |>
		dplyr::slice_head(n = top_n)
	}

	ggplot2::ggplot(
		plot_df,
		ggplot2::aes(
			x = .data$M_score,
			y = .data$R_score
		)
	) +
	ggplot2::geom_point(
		ggplot2::aes(color = .data$Hit),
		size = 2,
		alpha = 0.8
	) +
	ggplot2::scale_color_manual(
		values = c("TRUE" = "red", "FALSE" = "grey70")
	) +
	ggplot2::geom_vline(
		xintercept = m_cutoff,
		linetype = "dashed"
	) +
	ggplot2::geom_hline(
		yintercept = r_cutoff,
		linetype = "dashed"
	) +
	ggplot2::geom_text(
		data = label_df,
		ggplot2::aes(
			x = .data$M_score,
			y = .data$R_score,
			label = .data$plot_label
		),
		inherit.aes = FALSE,
		size = 3,
		check_overlap = TRUE
	) +
	ggplot2::theme_bw(base_size = 13) +
	ggplot2::labs(
		title = "Movement-Reproducibility plot",
		x = "M-score",
		y = "R-score",
		color = "Hit"
	)
}

plot_hit_fraction_by_organelle <- function(organelle_summary,
organelle_col = "final_location") {
	plot_df <- organelle_summary |>
	dplyr::mutate(hit_percent = 100 * .data$hit_fraction)

	ggplot2::ggplot(
		plot_df,
		ggplot2::aes(
			x = stats::reorder(.data[[organelle_col]], .data$hit_percent),
			y = .data$hit_percent,
			fill = .data[[organelle_col]]
		)
	) +
	ggplot2::geom_col() +
	ggplot2::coord_flip() +
	ggplot2::theme_bw(base_size = 13) +
	ggplot2::theme(legend.position = "none") +
	ggplot2::labs(
		x = "Final localization",
		y = "MR-hit fraction (%)",
		title = "MR-hit fraction by localization"
	)
}

plot_transition_sankey <- function(transition_df, stratum_width = 0.20) {
	sankey_df <- transition_df |>
	dplyr::filter(!is.na(.data$Control), !is.na(.data$Treatment)) |>
	dplyr::count(.data$Control, .data$Treatment, name = "n") |>
	dplyr::mutate(
		Control_axis = paste0("Control: ", .data$Control),
		Treatment_axis = paste0("Treatment: ", .data$Treatment)
	)

	ggplot2::ggplot(
		sankey_df,
		ggplot2::aes(axis1 = .data$Control_axis, axis2 = .data$Treatment_axis, y = .data$n)
	) +
	ggalluvial::geom_alluvium(ggplot2::aes(fill = .data$Control), width = stratum_width, alpha = 0.85) +
	ggalluvial::geom_stratum(width = stratum_width, fill = "grey90", color = "grey40") +
	ggalluvial::stat_stratum(
		geom = "text",
		ggplot2::aes(label = make_transition_label(ggplot2::after_stat(stratum))),
		size = 4
	) +
	ggplot2::scale_x_discrete(limits = c("Control", "Treatment"), expand = c(0.1, 0.1)) +
	ggplot2::theme_bw(base_size = 13) +
	ggplot2::theme(panel.grid = ggplot2::element_blank()) +
	ggplot2::labs(
		title = "Organelle transition Sankey plot",
		x = NULL,
		y = "Number of proteins",
		fill = "Control"
	)
}

plot_transition_heatmap <- function(transition_df) {
	plot_df <- transition_df |>
	dplyr::count(.data$Control, .data$Treatment, name = "n")

	ggplot2::ggplot(
		plot_df,
		ggplot2::aes(x = .data$Treatment, y = .data$Control, fill = .data$n)
	) +
	ggplot2::geom_tile(color = "white") +
	ggplot2::geom_text(ggplot2::aes(label = .data$n), color = "yellow", size = 3) +
	ggplot2::scale_fill_gradient(low = "grey95", high = "navy") +
	ggplot2::theme_bw(base_size = 13) +
	ggplot2::labs(
		x = "Treatment predicted location",
		y = "Control predicted location",
		fill = "N",
		title = "Organelle transition counts"
	)
}

plot_delta_heatmap_gg <- function(mr_result,
                                  ctrl_mat,
                                  treat_mat,
                                  label_col = "Gene.Name",
                                  top_n = 50) {
  sig_df <- mr_result |>
    dplyr::filter(.data$Hit %in% TRUE) |>
    dplyr::arrange(dplyr::desc(.data$M_score)) |>
    dplyr::slice_head(n = top_n)

  shiny::validate(
    shiny::need(nrow(sig_df) > 0, "No MR hits available for heatmap.")
  )

  common_prots <- intersect(sig_df$UniqueID, rownames(ctrl_mat))
  shared_frac <- intersect(colnames(ctrl_mat), colnames(treat_mat))

  shiny::validate(
    shiny::need(length(common_prots) > 0, "No MR-hit proteins overlap with the control/treatment matrices."),
    shiny::need(length(shared_frac) > 0, "No shared fractions found between control and treatment matrices.")
  )

  delta <- treat_mat[common_prots, shared_frac, drop = FALSE] -
    ctrl_mat[common_prots, shared_frac, drop = FALSE]

  delta_scaled <- delta
  delta_scaled[!is.finite(delta_scaled)] <- NA_real_

  label_map <- if (label_col %in% colnames(sig_df)) {
    sig_df[[label_col]]
  } else {
    sig_df$UniqueID
  }

  names(label_map) <- sig_df$UniqueID

  heat_df <- as.data.frame(delta_scaled, stringsAsFactors = FALSE)
  heat_df$UniqueID <- rownames(heat_df)

  heat_df$Label <- paste0(label_map[heat_df$UniqueID], " [", heat_df$UniqueID, "]")
  heat_df$Label[is.na(heat_df$Label) | heat_df$Label == ""] <-
    heat_df$UniqueID[is.na(heat_df$Label) | heat_df$Label == ""]

  long_df <- tidyr::pivot_longer(
    heat_df,
    cols = dplyr::all_of(shared_frac),
    names_to = "Fraction",
    values_to = "DeltaZ"
  ) |>
    dplyr::mutate(
      Fraction = make_ordered_fraction_factor(.data$Fraction)
    )

  label_order <- long_df |>
    dplyr::group_by(.data$Label) |>
    dplyr::summarise(
      MeanDeltaZ = mean(.data$DeltaZ, na.rm = TRUE),
      .groups = "drop"
    ) |>
    dplyr::arrange(.data$MeanDeltaZ) |>
    dplyr::pull(.data$Label)

  long_df <- long_df |>
    dplyr::mutate(
      Label = factor(.data$Label, levels = label_order)
    )

  ggplot2::ggplot(
    long_df,
    ggplot2::aes(
      x = .data$Fraction,
      y = .data$Label,
      fill = .data$DeltaZ
    )
  ) +
    ggplot2::geom_tile(
      color = "grey85",
      linewidth = 0.2
    ) +
    ggplot2::scale_fill_gradient2(
      low = "blue",
      mid = "white",
      high = "red",
      midpoint = 0,
      na.value = "grey90",
      name = "Treatment - control"
    ) +
    ggplot2::scale_x_discrete(drop = FALSE) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      axis.text.y = ggplot2::element_text(size = 7)
    ) +
    ggplot2::labs(
      x = "Fraction",
      y = NULL,
      title = "Delta profile heatmap"
    )
}


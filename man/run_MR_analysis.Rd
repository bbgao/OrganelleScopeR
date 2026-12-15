\name{run_MR_analysis}
\alias{run_MR_analysis}
\title{Screen replicate-paired protein profile redistribution}
\description{Screen replicate-paired protein profile redistribution.}
\usage{
run_MR_analysis(exprs_mat, pheno_df, feature_df = NULL,
                            label_cols = c("Protein.ID", "Gene.Name"),
                            treatment_col = "Treatments", replicate_col = "Replicate",
                            fraction_col = "Fraction", control_label = "Control", treated_label = "Treatment",
                            movement_cutoff = -log10(0.05), reproducibility_cutoff = 0.6,
                            min_fraction_prop = 0.6, min_shared_fractions = 3,
                            min_significant_replicates = 2, center_profiles = TRUE, seed = 1701)
}
\arguments{
\item{exprs_mat}{Numeric protein-by-sample matrix with unique row and column identifiers. Missing observations are NA.}
\item{pheno_df}{Sample metadata with sampleid or matching row names and condition, replicate and fraction columns.}
\item{feature_df}{Protein metadata with UniqueID or matching row names and available annotations.}
\item{label_cols}{Annotation columns copied into the result by UniqueID.}
\item{treatment_col}{Metadata column containing condition labels.}
\item{replicate_col}{Metadata column identifying genuinely matched control-treatment replicate pairs.}
\item{fraction_col}{Metadata column containing fraction labels.}
\item{control_label}{Exact label of the control condition.}
\item{treated_label}{Exact label of the comparison condition.}
\item{movement_cutoff}{Minimum M score, defined as negative log10 of BH-adjusted combined P. Default corresponds to 0.05.}
\item{reproducibility_cutoff}{Minimum median correlation of replicate-pair delta profiles.}
\item{min_fraction_prop}{Minimum proportion of shared fractions within a matched replicate pair.}
\item{min_shared_fractions}{Minimum number of shared fractions per matched pair.}
\item{min_significant_replicates}{Minimum count of replicate pairs with approximate P below 0.05.}
\item{center_profiles}{If TRUE, subtract each delta-profile mean before MR, removing additive profile-level shifts.}
\item{seed}{Random seed scoped to the call; the caller RNG state is restored.}
}
\value{Returns a data frame with UniqueID, Combined_P, FDR, M_score, R_score, Significant_replicates, Valid_replicates and Hit, with diagnostics and settings attributes.}
\details{Complete profiles enter a robust covariance fit in their nonzero principal-component subspace. Chi-square tail probabilities are approximate outlier probabilities, combined using Fisher statistics and adjusted using BH. The background is assumed to be dominated by unchanged proteins. Replicate pairs are assumed independent. This is not a benchmarked translocation test or a replacement for biological validation.}

\name{make_transition_results}
\alias{make_transition_results}
\title{Assign condition profiles against control reference centroids}
\description{Assign condition profiles against control reference centroids.}
\usage{
make_transition_results(exprs_mat,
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
                                    transition_marker_sources = c("pRoloc", "DOMABC", "GO_CC_high_conf", "User supplied", "Synthetic marker"))
}
\arguments{
\item{exprs_mat}{Numeric protein-by-sample matrix with unique row and column identifiers. Missing observations are NA.}
\item{pheno_df}{Sample metadata with sampleid or matching row names and condition, replicate and fraction columns.}
\item{feature_df}{Protein metadata with UniqueID or matching row names and available annotations.}
\item{mr_result}{MR result table produced by run_MR_analysis.}
\item{treatment_col}{Metadata column containing condition labels.}
\item{fraction_col}{Metadata column containing fraction labels.}
\item{control_label}{Exact label of the control condition.}
\item{treated_label}{Exact label of the comparison condition.}
\item{organelle_col}{Feature column containing localization labels.}
\item{source_col}{Annotation source column; NULL explicitly uses all eligible labels.}
\item{transition_min_markers_per_organelle}{Minimum complete non-MR-hit reference proteins required per class.}
\item{transition_marker_sources}{Allowed reference annotation sources when source_col is present.}
}
\value{A list with average matrices, centroids, reference markers, prediction tables, transition_df, merged_df, consistency summaries and organelle_summary.}
\details{Both conditions use the same control-derived centroids over shared fractions. MR-hit reference markers are excluded. In-sample annotation agreement is descriptive, not held-out accuracy. Reassignment is distinct from the MR-hit flag.}

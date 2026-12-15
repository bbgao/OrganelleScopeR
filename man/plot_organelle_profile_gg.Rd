\name{plot_organelle_profile_gg}
\alias{plot_organelle_profile_gg}
\title{Plot organelle profile gg}
\description{Plot organelle profile gg.}
\usage{
plot_organelle_profile_gg(exprs_mat,
	pheno_df,
	feature_df,
	organelle,
	organelle_col = "final_location",
	treatment_col = "Treatments",
	fraction_col = "Fraction",
	plot_all = TRUE,
	plot_mean = TRUE,
combine_conditions = FALSE)
}
\arguments{
\item{exprs_mat}{Numeric protein-by-sample matrix with unique row and column identifiers. Missing observations are NA.}
\item{pheno_df}{Sample metadata with sampleid or matching row names and condition, replicate and fraction columns.}
\item{feature_df}{Protein metadata with UniqueID or matching row names and available annotations.}
\item{organelle}{Selected localization category or categories.}
\item{organelle_col}{Feature column containing localization labels.}
\item{treatment_col}{Metadata column containing condition labels.}
\item{fraction_col}{Metadata column containing fraction labels.}
\item{plot_all}{Show individual protein traces.}
\item{plot_mean}{Show condition mean traces.}
\item{combine_conditions}{Overlay conditions in one panel.}
}
\value{A plot object for ggplot-based helpers, a data frame for table helpers, or the named value described by the function.}
\details{See the package README and the supplied example analysis for the input contract and workflow.}

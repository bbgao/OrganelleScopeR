\name{plot_protein_profile_gg}
\alias{plot_protein_profile_gg}
\title{Plot protein profile gg}
\description{Plot protein profile gg.}
\usage{
plot_protein_profile_gg(exprs_mat,
	pheno_df,
	feature_df,
	protein,
	protein_col = "Gene.Name",
	treatment_col = "Treatments",
fraction_col = "Fraction")
}
\arguments{
\item{exprs_mat}{Numeric protein-by-sample matrix with unique row and column identifiers. Missing observations are NA.}
\item{pheno_df}{Sample metadata with sampleid or matching row names and condition, replicate and fraction columns.}
\item{feature_df}{Protein metadata with UniqueID or matching row names and available annotations.}
\item{protein}{Protein identifier or label to display.}
\item{protein_col}{Feature column used to match the protein.}
\item{treatment_col}{Metadata column containing condition labels.}
\item{fraction_col}{Metadata column containing fraction labels.}
}
\value{A plot object for ggplot-based helpers, a data frame for table helpers, or the named value described by the function.}
\details{See the package README and the supplied example analysis for the input contract and workflow.}

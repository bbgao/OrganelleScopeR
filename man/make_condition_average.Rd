\name{make_condition_average}
\alias{make_condition_average}
\title{Make condition average}
\description{Make condition average.}
\usage{
make_condition_average(exprs_mat, pheno_df,
                                   treatment_col = "Treatments", fraction_col = "Fraction")
}
\arguments{
\item{exprs_mat}{Numeric protein-by-sample matrix with unique row and column identifiers. Missing observations are NA.}
\item{pheno_df}{Sample metadata with sampleid or matching row names and condition, replicate and fraction columns.}
\item{treatment_col}{Metadata column containing condition labels.}
\item{fraction_col}{Metadata column containing fraction labels.}
}
\value{A named list of protein-by-fraction matrices, one per condition, preserving protein row names.}
\details{See the package README and the supplied example analysis for the input contract and workflow.}

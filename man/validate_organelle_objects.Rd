\name{validate_organelle_objects}
\alias{validate_organelle_objects}
\title{Validate organelle objects}
\description{Validate organelle objects.}
\usage{
validate_organelle_objects(objects)
}
\arguments{
\item{objects}{Named list containing exprs_norm, pheno_df and feature_df, or data_results and data_wide with explicit metadata or documented sample names.}
}
\value{A list reporting whether a required object set is present; full value and identifier validation occurs during bundle assembly.}
\details{See the package README and the supplied example analysis for the input contract and workflow.}

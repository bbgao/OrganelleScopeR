\name{as_organelle_bundle}
\alias{as_organelle_bundle}
\title{Validate and assemble OrganelleScopeR inputs}
\description{Validate and assemble OrganelleScopeR inputs.}
\usage{
as_organelle_bundle(objects,
                            species = getOption("OrganelleScopeR.species", "mouse"),
                            svm_confidence_cutoff = 0.7,
                            go_confidence_cutoff = 0.6)
}
\arguments{
\item{objects}{Named list containing exprs_norm, pheno_df and feature_df, or data_results and data_wide with explicit metadata or documented sample names.}
\item{species}{Organism for installed annotation resources: mouse, human, rat, or other with user-supplied annotations.}
\item{svm_confidence_cutoff}{Minimum SVM class probability for assignment during annotation.}
\item{go_confidence_cutoff}{Minimum GO keyword evidence share; this is not a calibrated probability.}
}
\value{A list with mode, exprs_norm, pheno_df, feature_df, objects and provenance.}
\details{Prepared inputs preserve supplied values. xOmics inputs require explicit protein keys and sample metadata or names Condition_R1_Ffraction. Optional objects$profile_scaling="row_zscore" performs across-sample row scaling without imputing missing values. It does not normalize experimental fraction yields. Uploaded result tables are not automatically activated in the app.}

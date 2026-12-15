\name{run_svm_classification}
\alias{run_svm_classification}
\title{Fit a radial-kernel localization classifier}
\description{Fit a radial-kernel localization classifier.}
\usage{
run_svm_classification(exprs_mat,
                                   feature_df,
                                   organelle_col = "consensus_location",
                                   prob = TRUE,
                                   cost = 10,
                                   gamma = NULL,
                                   seed = 1701)
}
\arguments{
\item{exprs_mat}{Numeric protein-by-sample matrix with unique row and column identifiers. Missing observations are NA.}
\item{feature_df}{Protein metadata with UniqueID or matching row names and available annotations.}
\item{organelle_col}{Feature column containing localization labels.}
\item{prob}{Whether to calculate class probability estimates.}
\item{cost}{Radial-kernel SVM cost parameter.}
\item{gamma}{SVM gamma; NULL uses the inverse number of variable training columns.}
\item{seed}{Random seed scoped to the call; the caller RNG state is restored.}
}
\value{A list containing the annotated feature_df, fitted model, variable-column indicator and settings.}
\details{Input rows are aligned by UniqueID. Complete labeled profiles train the model; prediction missing values use training-column medians. Curated labels are not overwritten by this function. Probability estimates are not calibrated validation accuracy. No cross-validation performance estimate is reported.}

\name{classify_mr_hits}
\alias{classify_mr_hits}
\title{Classify mr hits}
\description{Classify mr hits.}
\usage{
classify_mr_hits(result, movement_cutoff = -log10(0.05),
                            reproducibility_cutoff = 0.6, min_significant_replicates = 2)
}
\arguments{
\item{result}{MR result table to reclassify without refitting.}
\item{movement_cutoff}{Minimum M score, defined as negative log10 of BH-adjusted combined P. Default corresponds to 0.05.}
\item{reproducibility_cutoff}{Minimum median correlation of replicate-pair delta profiles.}
\item{min_significant_replicates}{Minimum count of replicate pairs with approximate P below 0.05.}
}
\value{The input table with its Hit column updated using the supplied thresholds.}
\details{See the package README and the supplied example analysis for the input contract and workflow.}

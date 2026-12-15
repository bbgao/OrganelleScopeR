\name{run_go_organelle_annotation}
\alias{run_go_organelle_annotation}
\title{Run go organelle annotation}
\description{Run go organelle annotation.}
\usage{
run_go_organelle_annotation(genes,
                                        species = "mouse",
                                        organelle_keywords = default_organelle_keywords())
}
\arguments{
\item{genes}{Gene symbols for installed GO cellular component annotation.}
\item{species}{Organism for installed annotation resources: mouse, human, rat, or other with user-supplied annotations.}
\item{organelle_keywords}{Named list of keyword sets for GO cellular component terms.}
}
\value{A gene-level table of keyword evidence shares, Primary_location, Secondary_location and Confidence; unavailable resources produce a warning and unassigned labels.}
\details{See the package README and the supplied example analysis for the input contract and workflow.}

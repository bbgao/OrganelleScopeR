\name{export_analysis_bundle}
\alias{export_analysis_bundle}
\title{Export analysis data and results}
\description{Export analysis data and results.}
\usage{
export_analysis_bundle(bundle, file, results = list(), settings = list())
}
\arguments{
\item{bundle}{Validated OrganelleScopeR data bundle.}
\item{file}{Output path for the RDS bundle.}
\item{results}{Named list of analysis results.}
\item{settings}{Named list of analysis settings.}
}
\value{Invisibly returns the normalized output path.}
\details{Writes an RDS list containing data, results, settings, provenance, package version and session information. No AI service or external network transmission is involved.}

\name{load_term2gene_file}
\alias{load_term2gene_file}
\title{Load term2gene file}
\description{Load term2gene file.}
\usage{
load_term2gene_file(path, filename = path)
}
\arguments{
\item{path}{Path to an input file.}
\item{filename}{Original file name, used to determine type when a temporary upload path has no extension.}
}
\value{A unique two-column data frame named term and gene.}
\details{See the package README and the supplied example analysis for the input contract and workflow.}

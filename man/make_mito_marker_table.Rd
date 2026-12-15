\name{make_mito_marker_table}
\alias{make_mito_marker_table}
\title{Make mito marker table}
\description{Make mito marker table.}
\usage{
make_mito_marker_table(mito_markers = get_mouse_mito_markers())
}
\arguments{
\item{mito_markers}{Named list of gene groups; default mouse lists are exploratory, nonexclusive examples.}
}
\value{A data frame with Gene.Name and Mito_component columns. Genes may appear in multiple components.}
\details{See the package README and the supplied example analysis for the input contract and workflow.}

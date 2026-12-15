\name{run_dimred}
\alias{run_dimred}
\title{Embed protein profiles for exploratory visualization}
\description{Embed protein profiles for exploratory visualization.}
\usage{
run_dimred(mat, method = "PCA", dims = c(1, 2), methargs = list(), groups = NULL, seed = 1701)
}
\arguments{
\item{mat}{Numeric matrix with features in rows and measurements in columns.}
\item{method}{Requested algorithm. Dimensional reduction supports PCA, MDS, T-SNE, UMAP and LDA. Enrichment supports ORA and GSEA.}
\item{dims}{Two positive dimension indices. Two-dimensional LDA requires at least three classes.}
\item{methargs}{Named list of additional method parameters.}
\item{groups}{One class label per matrix row, required for LDA.}
\item{seed}{Random seed scoped to the call; the caller RNG state is restored.}
}
\value{A list with coords, xlab, ylab, method and diagnostics.}
\details{Entirely missing profiles are rejected. Nonvariable columns are removed; remaining missing entries are filled by column medians only within this visualization. LDA is supervised and cannot validate the labels used to fit it.}

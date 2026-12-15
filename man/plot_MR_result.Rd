\name{plot_MR_result}
\alias{plot_MR_result}
\title{Plot mr result}
\description{Plot mr result.}
\usage{
plot_MR_result(mr_result,
	label_col = "Gene.Name",
	label_hits_only = TRUE,
	m_cutoff = -log10(0.05),
	r_cutoff = 0.6,
	max_overlaps = 100,
top_n = NULL)
}
\arguments{
\item{mr_result}{MR result table produced by run_MR_analysis.}
\item{label_col}{Protein annotation column used for plot labels.}
\item{label_hits_only}{Whether to label only selected MR candidates.}
\item{m_cutoff}{Movement threshold shown on the plot.}
\item{r_cutoff}{Reproducibility threshold shown on the plot.}
\item{max_overlaps}{Retained plotting argument; base text uses overlap checking.}
\item{top_n}{Maximum displayed or labeled proteins.}
}
\value{A plot object for ggplot-based helpers, a data frame for table helpers, or the named value described by the function.}
\details{See the package README and the supplied example analysis for the input contract and workflow.}

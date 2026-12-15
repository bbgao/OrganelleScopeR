\name{plot_delta_heatmap_gg}
\alias{plot_delta_heatmap_gg}
\title{Plot delta heatmap gg}
\description{Plot delta heatmap gg.}
\usage{
plot_delta_heatmap_gg(mr_result,
                                  ctrl_mat,
                                  treat_mat,
                                  label_col = "Gene.Name",
                                  top_n = 50)
}
\arguments{
\item{mr_result}{MR result table produced by run_MR_analysis.}
\item{ctrl_mat}{Control condition-average matrix.}
\item{treat_mat}{Treatment condition-average matrix.}
\item{label_col}{Protein annotation column used for plot labels.}
\item{top_n}{Maximum displayed or labeled proteins.}
}
\value{A plot object for ggplot-based helpers, a data frame for table helpers, or the named value described by the function.}
\details{See the package README and the supplied example analysis for the input contract and workflow.}

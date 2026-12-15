\name{plot_transition_sankey}
\alias{plot_transition_sankey}
\title{Plot transition sankey}
\description{Plot transition sankey.}
\usage{
plot_transition_sankey(transition_df, stratum_width = 0.20)
}
\arguments{
\item{transition_df}{Protein-level table with Control and Treatment assignments.}
\item{stratum_width}{Width of the alluvial plot label columns.}
}
\value{A plot object for ggplot-based helpers, a data frame for table helpers, or the named value described by the function.}
\details{See the package README and the supplied example analysis for the input contract and workflow.}

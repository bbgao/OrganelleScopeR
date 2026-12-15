\name{load_example_data}
\alias{load_example_data}
\title{Load the bundled synthetic example}
\description{Load the bundled synthetic example.}
\usage{
load_example_data()
}
\value{A validated data bundle with 240 artificial proteins and 36 samples.}
\details{The fixture has two conditions, three matched replicate pairs and six fractions. It is not an experimental dataset and cannot establish biological performance.}
\examples{
x <- load_example_data()
dim(x$exprs_norm)
}

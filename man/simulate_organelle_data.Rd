\name{simulate_organelle_data}
\alias{simulate_organelle_data}
\title{Simulate organelle data}
\description{Simulate organelle data.}
\usage{
simulate_organelle_data(n_proteins = 240, replicates = 3, seed = 1701)
}
\arguments{
\item{n_proteins}{Number of artificial proteins to simulate, at least 40.}
\item{replicates}{Number of matched replicate pairs, at least two.}
\item{seed}{Random seed scoped to the call; the caller RNG state is restored.}
}
\value{A validated synthetic data bundle; this R simulation is separate from the bundled fixed CSV fixture.}
\details{See the package README and the supplied example analysis for the input contract and workflow.}

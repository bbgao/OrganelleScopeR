\name{run_app}
\alias{run_app}
\title{Run app}
\description{Run app.}
\usage{
run_app(host = "127.0.0.1", port = getOption("shiny.port", NULL), launch.browser = interactive())
}
\arguments{
\item{host}{Network interface for the local Shiny server.}
\item{port}{Port for the Shiny server; NULL lets Shiny choose.}
\item{launch.browser}{Whether to open a browser.}
}
\value{Runs the Shiny application until the session is stopped.}
\details{See the package README and the supplied example analysis for the input contract and workflow.}

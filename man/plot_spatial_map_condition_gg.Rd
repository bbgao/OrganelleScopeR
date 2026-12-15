\name{plot_spatial_map_condition_gg}
\alias{plot_spatial_map_condition_gg}
\title{Plot spatial map condition gg}
\description{Plot spatial map condition gg.}
\usage{
plot_spatial_map_condition_gg(exprs_mat,
                                          pheno_df,
                                          feature_df,
                                          organelle_col = "final_location",
                                          treatment_col = "Treatments",
                                          fraction_col = "Fraction",
                                          method = "PCA",
                                          highlight_organelles = NULL,
                                          show_vectors = TRUE,
                                          separate_plots = FALSE,
                                          use_alpha = TRUE,
                                          use_size = TRUE,
                                          alpha_min = 0.05,
                                          alpha_max = 0.85,
                                          cex_min = 1.0,
                                          cex_max = 3.0,
                                          point_size = 1.6,
                                          seed = 123)
}
\arguments{
\item{exprs_mat}{Numeric protein-by-sample matrix with unique row and column identifiers. Missing observations are NA.}
\item{pheno_df}{Sample metadata with sampleid or matching row names and condition, replicate and fraction columns.}
\item{feature_df}{Protein metadata with UniqueID or matching row names and available annotations.}
\item{organelle_col}{Feature column containing localization labels.}
\item{treatment_col}{Metadata column containing condition labels.}
\item{fraction_col}{Metadata column containing fraction labels.}
\item{method}{Requested algorithm. Dimensional reduction supports PCA, MDS, T-SNE, UMAP and LDA. Enrichment supports ORA and GSEA.}
\item{highlight_organelles}{Localization categories to emphasize.}
\item{show_vectors}{Display organelle text labels; no movement arrows are calculated.}
\item{separate_plots}{Create condition panels with shared, identical protein coordinates and condition-dependent point aesthetics.}
\item{use_alpha}{Scale point transparency by mean supplied value.}
\item{use_size}{Scale point size by mean supplied value.}
\item{alpha_min}{Minimum point transparency.}
\item{alpha_max}{Maximum point transparency.}
\item{cex_min}{Minimum point size.}
\item{cex_max}{Maximum point size.}
\item{point_size}{Point size when scaling is disabled.}
\item{seed}{Random seed scoped to the call; the caller RNG state is restored.}
}
\value{A plot object for ggplot-based helpers, a data frame for table helpers, or the named value described by the function.}
\details{See the package README and the supplied example analysis for the input contract and workflow.}

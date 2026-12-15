\name{compute_fraction_shift}
\alias{compute_fraction_shift}
\title{Calculate an organelle or component fraction-pair shift}
\description{Calculate an organelle or component fraction-pair shift.}
\usage{
compute_fraction_shift(exprs_mat, pheno_df, feature_df,
                               treatment_col = "Treatments", fraction_col = "Fraction",
                               control_label = "Control", treated_label = "Treatment",
                               fraction_a = "3K", fraction_b = "6K", gene_col = "Gene.Name",
                               organelle_col = "final_location", organelle = "Mitochondrion",
                               marker_table = NULL)
}
\arguments{
\item{exprs_mat}{Numeric protein-by-sample matrix with unique row and column identifiers. Missing observations are NA.}
\item{pheno_df}{Sample metadata with sampleid or matching row names and condition, replicate and fraction columns.}
\item{feature_df}{Protein metadata with UniqueID or matching row names and available annotations.}
\item{treatment_col}{Metadata column containing condition labels.}
\item{fraction_col}{Metadata column containing fraction labels.}
\item{control_label}{Exact label of the control condition.}
\item{treated_label}{Exact label of the comparison condition.}
\item{fraction_a}{First fraction label A.}
\item{fraction_b}{Second fraction label B.}
\item{gene_col}{Feature column containing gene symbols.}
\item{organelle_col}{Feature column containing localization labels.}
\item{organelle}{Selected localization category or categories.}
\item{marker_table}{Optional data frame with gene and component columns; exact symbol matches are used.}
}
\value{A list with protein_scores, shift_score, component_summary, strong_candidates, peak_wide and settings.}
\details{The score is Treatment(A-B) minus Control(A-B) on the supplied scale. Peaks are compared over shared fractions; missing profiles and tied maxima have no assigned peak. Overlapping components expand membership only; protein_scores and peak counts retain unique proteins. No inferential test across proteins is performed.}

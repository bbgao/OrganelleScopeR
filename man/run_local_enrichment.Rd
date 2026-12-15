\name{run_local_enrichment}
\alias{run_local_enrichment}
\title{Test local gene sets for redistribution-associated enrichment}
\description{Test local gene sets for redistribution-associated enrichment.}
\usage{
run_local_enrichment(mr_result, term2gene, method = c("ORA", "GSEA"),
                                 use_hit_for_ora = TRUE, min_gs_size = 10, max_gs_size = 500,
                                 gsea_p_cutoff = 1, ora_p_cutoff = 1, ora_q_cutoff = 1)
}
\arguments{
\item{mr_result}{MR result table produced by run_MR_analysis.}
\item{term2gene}{Two-column term-to-gene mapping, or a supported named gene-set data frame.}
\item{method}{Requested algorithm. Dimensional reduction supports PCA, MDS, T-SNE, UMAP and LDA. Enrichment supports ORA and GSEA.}
\item{use_hit_for_ora}{Use Hit selections for ORA; FALSE uses unadjusted combined P below 0.10.}
\item{min_gs_size}{Minimum gene-set size within the eligible measured universe.}
\item{max_gs_size}{Maximum gene-set size within the eligible measured universe.}
\item{gsea_p_cutoff}{Adjusted P cutoff applied after GSEA. One retains all tested sets.}
\item{ora_p_cutoff}{Adjusted P cutoff applied after ORA. One retains all tested sets.}
\item{ora_q_cutoff}{Retained interface argument; no q-value estimation is performed. BH-adjusted P is used.}
}
\value{A list with result_df, result, ranked_gene_list, ora_genes, universe and settings.}
\details{ORA uses a hypergeometric test over all eligible measured genes and BH correction across size-eligible sets, including zero-overlap sets. GSEA requires fgsea and uses scoreType="pos" on M_score times max(R_score,0). This tests movement strength, not activation or biological direction. Multi-gene labels are omitted; repeated genes use the maximum movement score.}

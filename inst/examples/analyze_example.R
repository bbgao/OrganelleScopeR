# =============================================================================
# File: inst/examples/analyze_example.R
# Project: OrganelleScopeR
# Version: 1.0.0
# Date: 2026-12-23
# Author: Benbo Gao <gaobenbo@gmail.com>
# Organization: Biomedical Research Center of Sir Run Run Shaw Hospital,
#   Zhejiang University School of Medicine, Hangzhou 310016
# Copyright (c) 2026 Benbo Gao. Licensed under the MIT License.
# Purpose: Demonstrate programmatic analysis with example data.
# =============================================================================

library(OrganelleScopeR)
b <- load_example_data()
mr <- run_MR_analysis(b$exprs_norm, b$pheno_df, b$feature_df)
tr <- make_transition_results(b$exprs_norm, b$pheno_df, b$feature_df, mr_result = mr,
                              control_label = "Control", treated_label = "Treatment")
shift <- compute_fraction_shift(b$exprs_norm, b$pheno_df, b$feature_df)
t2g <- load_term2gene_file(system.file("extdata", "term2gene.csv", package = "OrganelleScopeR"))
ora <- run_local_enrichment(mr, t2g, method = "ORA")
out <- "OrganelleScopeR_example_results"
dir.create(out, showWarnings = FALSE)
write.csv(mr, file.path(out, "MR_results.csv"), row.names = FALSE)
write.csv(tr$transition_df, file.path(out, "transitions.csv"), row.names = FALSE)
write.csv(shift$protein_scores, file.path(out, "fraction_shift.csv"), row.names = FALSE)
write.csv(ora$result_df, file.path(out, "ORA_results.csv"), row.names = FALSE)
ggplot2::ggsave(file.path(out, "MR_plot.pdf"), plot_MR_result(mr), width = 7, height = 5)
export_analysis_bundle(b, file.path(out, "analysis_bundle.rds"), results = list(mr = mr, transitions = tr, shift = shift, enrichment = ora),
                       settings = list(mr = attr(mr, "settings"), shift = shift$settings, enrichment = ora$settings))

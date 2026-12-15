# OrganelleScopeR v1.0.0

OrganelleScopeR is an R package and Shiny application for fractionation-based
organelle proteomics. It connects localization annotation, profile exploration,
redistribution screening, control-reference transitions, fraction-pair shifts
and local gene-set enrichment.

Author and maintainer: **Benbo Gao** (gaobenbo@gmail.com). License: **MIT**.

## Install and launch

Use R 4.2 or later with compatible package versions. From the extracted
`OrganelleScopeR` source directory:

```r
source("install_dependencies.R")
install.packages(".", repos = NULL, type = "source")
OrganelleScopeR::run_app()
```

Alternatively, open `OrganelleScopeR.Rproj` and run the root `app.R` in RStudio.
The source launcher requires `pkgload` and the package's core dependencies.
It loads the package namespace; no user-specific paths or global source order
are required. The default upload limit is 2 GiB. Set
`options(OrganelleScopeR.maxRequestSize = 4 * 1024^3)` before launch to change it.

MR requires `rrcov`; SVM requires `e1071`; UMAP requires `umap`; t-SNE requires
`Rtsne`; GSEA requires `fgsea`. ORA uses R's hypergeometric distribution.
Optional local GO/pRoloc annotation requires the corresponding installed
Bioconductor packages. To install them explicitly:

```r
options(OrganelleScopeR.install_bioc = TRUE)
source("install_dependencies.R")
```

No packages are installed during app launch or analysis. No model API is used.

## Start with the example

In the Data tab, click **Load synthetic example**. The example contains 240
artificial proteins, 36 samples, two conditions, three matched replicate pairs,
and six fractions. All SYN gene identifiers and all measurements are synthetic.
It is a demonstration fixture, not experimental evidence or a benchmark.

```r
library(OrganelleScopeR)
b <- load_example_data()
mr <- run_MR_analysis(b$exprs_norm, b$pheno_df, b$feature_df)
plot_MR_result(mr)
shift <- compute_fraction_shift(b$exprs_norm, b$pheno_df, b$feature_df,
                                fraction_a = "3K", fraction_b = "6K")
head(shift$protein_scores)
```

A complete example is installed at:

```r
system.file("examples", "analyze_example.R", package = "OrganelleScopeR")
```

Run that script from a writable working directory. Its outputs are generated
by your R installation. `simulate_organelle_data()` supplies a separate R-native
simulation when different protein or replicate counts are needed.

## Input contract

Prepared RData/RDS files contain a named list or RData objects:

| Object | Required structure |
|---|---|
| `exprs_norm` | Numeric protein-by-sample matrix; unique protein row names and sample column names |
| `pheno_df` | Sample metadata; `sampleid` or matching row names; `Treatments`, `Replicate`, `Fraction` for the full workflow |
| `feature_df` | Protein metadata; `UniqueID` or matching row names; optional `Protein.ID`, `Gene.Name` and localization/source fields |

Common `Condition`/`Treatment`, `replicate`/`BioRep`, and `fraction` aliases are
copied into the standard column names. Other column names can be mapped in the
analysis modules; rename them to the standard fields for the simple profile
views. Fraction factors preserve user-specified level order; numeric fraction
labels are naturally ordered. Fractions remain categorical, equally spaced
positions in profile plots.

xOmics inputs contain `data_results` and `data_wide`, plus `MetaData` when
available. `data_results$UniqueID` must match `data_wide$UniqueID` or its row
names exactly. The import never assumes that equal row counts imply alignment.
Without `MetaData`, every numeric sample column must use the explicit
`Condition_R1_Ffraction` naming convention. Ambiguous names produce an error.

Prepared values are preserved. xOmics values are preserved by default; row
z-scoring is an explicit option. NA values remain missing. Infinite values,
duplicate identifiers, unmatched required metadata and text assay columns are
rejected. Extra metadata rows are ignored after matching the matrix identifiers.
Previously computed results in an uploaded file are not automatically activated;
recompute them for the loaded dataset and comparison.

Normalization, acquisition-platform import and differential abundance are
upstream tasks. [ProteoScopeR](https://github.com/bbgao/ProteoScopeR) can supply
normalized data, but fraction-specific metadata and the OrganelleScopeR contract
still need to be supplied. Direct compatibility with every ProteoScopeR export
is not claimed.

## Workflow and interpretation

1. **Data:** import and inspect sample and feature metadata; use explicit
   normalization choices. A progress indicator reports loading and preparation.
2. **Annotation:** inspect localization/source fields and optional SVM
   probabilities. Fill unassigned proteins with an explicit SVM action only
   after reviewing the training labels. xOmics input without localization labels
   can use installed GO/pRoloc resources and explicitly named DOMABC input fields.
3. **Spatial Map:** explore PCA, MDS, t-SNE, UMAP or supervised LDA. Constant
   columns are excluded; median filling is confined to the map calculation.
   Condition panels use the same protein coordinates; point aesthetics reflect
   mean supplied values. They are not condition-specific movement maps.
4. **Profiles:** examine protein and organelle profiles. **Protein Explorer**
   also supports pasted marker lists. These views retain the input value scale.
5. **MR Analysis:** confirm genuine replicate pairing before running. Duplicate
   condition/replicate/fraction measurements must be aggregated explicitly.
6. **Transitions:** use the same control-derived reference centroids for both
   conditions; exclude MR-hit reference markers. Assignment is exploratory.
7. **Fraction Shift:** choose any two fraction labels and an organelle or custom
   component table. A positive score is Treatment(A-B) minus Control(A-B).
   Mouse mitochondrial example groups are optional and nonexclusive; use
   organism-specific custom genes for other species.
8. **Enrichment:** supply a local term-to-gene table. ORA uses the eligible
   measured-gene universe. GSEA is positive-tail enrichment of movement strength.
   Changing the adjusted P cutoff or number of terms uses cached results.
9. **Downloads:** export tables and an RDS bundle containing data, settings,
   results, gene sets when used, software version and R session information.

MR centers each treated-minus-control delta profile by default, removing
additive profile-level shifts on the supplied scale. On log2 intensities this
removes an overall log-fold change; it is not equivalent to removing
multiplicative shifts on raw linear intensities. Complete profiles enter a
robust covariance fit in the nonzero principal-component subspace, allowing
mean-centered or compositional profiles without inverting a singular covariance
matrix. Each pair yields approximate chi-square outlier probabilities. Fisher
combination and BH adjustment produce `FDR`; `M_score = -log10(FDR)`.
`R_score` is the median pairwise delta-profile correlation. The default candidate
rule is M >= -log10(0.05), R >= 0.6 and at least two replicate P values < 0.05.
Changing these cutoffs reclassifies the cached scores. Dependent transition and
enrichment results are cleared because their marker or hit sets have changed.

These are approximate screening statistics. The method assumes an adequately
large, mostly unchanged background and independent matched pairs. It does not
implement an unpaired design. Unequal fraction recovery, correlated proteins,
missingness, cell-type composition and altered organelle integrity can affect
the results. Candidate redistribution does not establish physical translocation.

GO evidence shares and SVM probabilities are not validated localization accuracy.
No automatic hyperparameter optimization, held-out SVM performance estimate,
biological benchmark or runtime scalability claim is provided. LDA cannot
independently validate its training labels. Transition consistency is measured
on the supplied annotations, not an independent test set.

ORA includes all size-eligible terms in BH correction, even zero-overlap terms;
the UI hides zero-overlap rows after testing. GSEA ranks genes by
`M_score * max(R_score, 0)` and uses the positive tail with `fgseaMultilevel`.
Neither result provides an activation/inhibition interpretation. Ambiguous
multi-gene labels are omitted; repeated gene symbols use the maximum rank score.
Component shift summaries do not treat proteins as biological replicates.

## R API and validation

Use `help(package = "OrganelleScopeR")` to list the documented public functions.
The package exports 30 functions; Shiny modules and implementation helpers stay
internal. Tests cover identifier alignment, missingness, matched designs,
rank-deficient MR profiles, permutation invariance, fraction-score arithmetic,
peak ties, overlapping marker groups, enrichment background, SVM alignment and
Shiny state reset.

```sh
Rscript tools/validate_release.R
R CMD build .
R CMD check --as-cran OrganelleScopeR_1.0.0.tar.gz
```

The included GitHub Actions workflow targets Linux release/devel, Windows and
macOS. It is a configuration, not evidence that those jobs have passed. See
`RELEASE_VALIDATION.md` for the checks actually completed in this delivery and
the remaining R execution checks.

## Citation and availability

Use `citation("OrganelleScopeR")` or `CITATION.cff` and record the exact version.
A public repository, hosted app URL, archival DOI and journal citation have not
yet been assigned in this release source. Add those identifiers after the
corresponding resources exist. Software is MIT-licensed; annotation resources
retain their own licenses.

# OrganelleScopeR v1.0.0 — validation record

This record describes checks actually performed on this distribution. The
software is prepared for review and runtime verification. It has not been
certified by a successful R installation, R test run, or R CMD check.

## Completed checks

| Check | Result and scope |
|---|---|
| Static syntax | All 28 R files parsed without error using tree-sitter-r through tree-sitter-language-pack 0.10.0. This is not the R interpreter. |
| Function definitions | 114 top-level functions in R/; no duplicate top-level function definitions. |
| Public interface | All 30 NAMESPACE exports have matching implementations and Rd help files. |
| Namespace declarations | Package-qualified namespace references in R/ match dependencies declared in DESCRIPTION. |
| Portability scan | No hardcoded drive paths, top-level library calls, or setwd calls in R/. |
| Synthetic data | 240 protein IDs and 36 sample IDs align across the CSV files; condition/replicate/fraction design cells are unique. |
| Figure arithmetic | Python calculations from the CSV fixture give median 3K-minus-6K shifts of 3.1812235836 for the planted profile-shift group and 0.0286159277 for the abundance-only group. These are descriptive fixture calculations, not outputs from executed R analyses. |
| Document review | The manuscript and Supporting Information were rendered to page images and visually inspected, including figures and tables. |

## Code review coverage

The reviewed implementation enforces identifier-based matching, preserves
missing measurements, and rejects ambiguous sample metadata. Statistical review
covers matched replicate design, shared-fraction alignment, rank-deficient
delta profiles, probability combination, reference-centroid assignment, and
measured-gene enrichment backgrounds. Fraction-shift summaries retain unique
protein scores separately from overlapping component memberships. Shiny state
invalidation clears dependent results when datasets, contrasts, or MR candidate
thresholds change. Export bundles retain input data, settings, results and
provenance.

These are implemented behaviors reviewed in source, not proof of their runtime
correctness. Approximate MR probabilities, annotation heuristics, SVM probability
estimates and reference assignment remain subject to the limitations described
in the README and manuscript.

## R verification still required

R is unavailable in the preparation environment. The 24 testthat cases have
been written but not executed. Package installation, R-native parsing, examples,
interactive Shiny use, and cross-platform checks have not run. The GitHub Actions
configuration is provided without a claim that any job has passed.

From the extracted source directory, in an R environment with the documented
dependencies installed:

```sh
Rscript tools/validate_release.R
R CMD build .
R CMD check --as-cran OrganelleScopeR_1.0.0.tar.gz
```

Install optional packages before validating their methods. Tests for unavailable
optional packages can be skipped by testthat; a successful run with skipped
tests does not verify those methods. Review the check log, resolve errors and
warnings, and retain the tested R/package versions. Run the included workflow
on Linux, Windows and macOS. In a browser, exercise example loading, annotation,
MR, transitions, fraction shifts, local enrichment, data replacement and export.

The accompanying source tar archive is assembled from the package files. It was
not produced by R CMD build and has not been tested with R CMD INSTALL. Rebuild
it with R CMD build for the verified public distribution.

## Interpretation of the example

All example proteins, gene identifiers and measurements are synthetic. The
illustrations demonstrate defined arithmetic and input structure. They do not
estimate detection power, false discovery rate, localization accuracy, runtime
performance or biological validity. The manuscript reports no empirical cardiac
case study or experimental proteomics deposition.

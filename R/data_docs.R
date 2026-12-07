#' @keywords internal
#' @importFrom rlang .data
"_PACKAGE"

#' Curated 51 Urological and Pan-Cancer Transcriptomic Signatures
#'
#' A named list of 51 character vectors containing HGNC-validated gene symbols
#' spanning 6 biological axes (T-cell Effector, Angiogenesis, Myeloid
#' Inflammation, TGF-beta/EMT Exclusion, TME Deconvolution, and Metabolism &
#' Cell Death).
#'
#' @format A named `list` of length 51.
"uro_signatures"

#' Metadata Catalog for the 51 Curated Signatures
#'
#' A `data.frame` containing literature provenance (PMID, citation), biological
#' axis, expected direction, single-cell compartment anchor, and valid HGNC gene
#' count for each signature in [uro_signatures].
#'
#' @format A `data.frame` with 51 rows and 11 columns.
"uro_signature_catalog"

#' Synthetic 3-Arm Urological Trial Mini Cohort
#'
#' A lightweight synthetic demonstration dataset (N = 90: 30 `ICI_Mono`,
#' 30 `ICI_Combo`, 30 `Targeted`) designed for fast 5-minute package examples,
#' vignettes, and unit tests. Real clinical trial cohorts are loaded via
#' [load_uro_cohort()] or [import_trial_cohort()].
#'
#' @format A named `list` with `cohort_id`, `cancer`, `expr`, `expr_scale`,
#'   `clinical`, and `qc`.
"uro_mini_cohort"

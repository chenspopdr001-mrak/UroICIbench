#' List Supported Urological Cancer Immunotherapy Cohorts
#'
#' Returns standardized metadata for the urological cancer clinical trials and
#' TCGA baseline control cohorts supported by \pkg{UroICIbench}, including
#' cancer type, treatment arms, available endpoints, and data compliance routes.
#'
#' @return A `data.frame` describing supported cohorts.
#' @export
#' @examples
#' list_uro_cohorts()
list_uro_cohorts <- function() {
  data.frame(
    cohort_id = c(
      "mini_demo", "IMmotion150", "CheckMate025", "JAVELIN101",
      "IMmotion151", "IMvigor210", "UC_GENOME_BLCA", "TCGA_KIRC", "TCGA_BLCA"
    ),
    cancer = c(
      "ccRCC", "ccRCC", "ccRCC", "ccRCC",
      "ccRCC", "BLCA", "BLCA", "ccRCC", "BLCA"
    ),
    arms = c(
      "ICI_Mono; ICI_Combo; Targeted (Synthetic N=90)",
      "ICI_Mono (Atezo); ICI_Combo (Atezo+Bev); Targeted (Sunitinib)",
      "ICI_Mono (Nivolumab); Targeted (Everolimus)",
      "ICI_Combo (Avelumab+Axitinib); Targeted (Sunitinib)",
      "ICI_Combo (Atezo+Bev); Targeted (Sunitinib)",
      "ICI_Mono (Atezolizumab)",
      "ICI_Mono (Anti-PD-1/PD-L1); Non_ICI",
      "TCGA_Baseline (Non-ICI)",
      "TCGA_Baseline (Non-ICI)"
    ),
    endpoints = c(
      "PFS, ORR", "PFS, ORR", "OS, PFS, ORR", "PFS",
      "PFS, ORR", "OS, ORR", "ORR", "OS, PFS", "OS, PFS"
    ),
    access_type = c(
      "bundled_demo", "open_direct", "open_supplement", "open_supplement",
      "controlled_adapter", "open_direct", "open_direct", "open_direct", "open_direct"
    ),
    stringsAsFactors = FALSE
  )
}

#' Load a Harmonized Urological Cohort
#'
#' Loads either the bundled 3-arm demonstration cohort (`"mini_demo"`) or a
#' locally harmonized `.rds` cohort object created during Phase 1 processing.
#'
#' @param cohort_id Character scalar identifying the cohort (e.g., `"mini_demo"`,
#'   `"IMmotion150"`, `"CheckMate025"`, `"JAVELIN101"`, `"IMvigor210"`).
#' @param path Optional directory or `.rds` file path containing harmonized
#'   cohort files. Ignored when `cohort_id = "mini_demo"`.
#' @return A named list with elements `cohort_id`, `cancer`, `expr` (numeric
#'   genes-by-samples matrix), `expr_scale`, `clinical` (`data.frame`), and `qc`.
#' @export
#' @examples
#' demo <- load_uro_cohort("mini_demo")
#' dim(demo$expr)
#' table(demo$clinical$arm_group)
load_uro_cohort <- function(cohort_id = "mini_demo", path = NULL) {
  if (!is.character(cohort_id) || length(cohort_id) != 1L) {
    stop("`cohort_id` must be a single character string.", call. = FALSE)
  }
  if (identical(cohort_id, "mini_demo")) {
    env <- new.env(parent = emptyenv())
    utils::data("uro_mini_cohort", package = "UroICIbench", envir = env)
    return(env$uro_mini_cohort)
  }
  if (is.null(path)) {
    stop(
      "For real cohorts, supply `path` pointing to a harmonized `.rds` file or directory. ",
      "Controlled EGA/dbGaP cohorts are never redistributed inside UroICIbench.",
      call. = FALSE
    )
  }
  rds_file <- if (dir.exists(path)) file.path(path, paste0(cohort_id, ".rds")) else path
  if (!file.exists(rds_file)) {
    stop("Harmonized cohort file not found: ", rds_file, call. = FALSE)
  }
  obj <- readRDS(rds_file)
  required_fields <- c("cohort_id", "cancer", "expr", "clinical")
  missing_fields <- setdiff(required_fields, names(obj))
  if (length(missing_fields) > 0L) {
    stop("Invalid cohort object; missing fields: ", paste(missing_fields, collapse = ", "), call. = FALSE)
  }
  obj$clinical <- harmonize_events(obj$clinical, cohort_id, raw_dir = if (dir.exists(path)) dirname(path) else dirname(dirname(path)))
  obj
}

#' Import and Harmonize a Local or Controlled Trial Cohort
#'
#' Compliant local adapter for user-supplied or EGA/dbGaP controlled-access
#' clinical trial datasets. Deduplicates gene symbols by highest mean expression,
#' optionally applies `log2(x + 1)` transformation, aligns expression columns
#' with clinical `sample_id`, and returns a standardized `UroICIbench` cohort
#' object ready for [score_signatures()] and [eval_treatment_interaction()].
#'
#' @param expr Numeric matrix or `data.frame` of expression values with HGNC
#'   gene symbols as rownames and sample IDs as colnames.
#' @param clinical A `data.frame` containing at least `sample_id` and `arm_group`.
#' @param cohort_id Character scalar naming the imported cohort.
#' @param cancer Character scalar (`"ccRCC"`, `"BLCA"`, or other cancer code).
#' @param log2_transform Logical; if `TRUE` and values are non-negative with
#'   max > 50, applies `log2(expr + 1)`.
#' @return A harmonized `UroICIbench` cohort list object.
#' @export
#' @examples
#' demo <- load_uro_cohort("mini_demo")
#' imp <- import_trial_cohort(demo$expr, demo$clinical, "LocalTrial", "ccRCC")
#' imp$qc$n_samples
import_trial_cohort <- function(expr, clinical, cohort_id = "CustomCohort",
                                cancer = "ccRCC", log2_transform = TRUE) {
  mat <- as.matrix(expr)
  storage.mode(mat) <- "numeric"
  if (is.null(rownames(mat)) || is.null(colnames(mat))) {
    stop("`expr` must have non-NULL rownames (gene symbols) and colnames (sample IDs).", call. = FALSE)
  }
  if (!is.data.frame(clinical) || !all(c("sample_id", "arm_group") %in% colnames(clinical))) {
    stop("`clinical` must be a data.frame containing `sample_id` and `arm_group`.", call. = FALSE)
  }

  keep <- !is.na(rownames(mat)) & nzchar(trimws(rownames(mat)))
  mat <- mat[keep, , drop = FALSE]
  rownames(mat) <- trimws(rownames(mat))
  colnames(mat) <- trimws(as.character(colnames(mat)))

  if (anyDuplicated(rownames(mat))) {
    ord <- order(rowMeans(mat, na.rm = TRUE), decreasing = TRUE)
    mat <- mat[ord, , drop = FALSE]
    mat <- mat[!duplicated(rownames(mat)), , drop = FALSE]
  }

  scale_label <- "as_supplied"
  if (isTRUE(log2_transform) && min(mat, na.rm = TRUE) >= 0 && max(mat, na.rm = TRUE) > 50) {
    mat <- log2(mat + 1)
    scale_label <- "log2(expr+1)"
  }

  clinical <- harmonize_events(clinical, cohort_id)
  clinical$sample_id <- trimws(as.character(clinical$sample_id))
  common_ids <- intersect(colnames(mat), clinical$sample_id)
  if (length(common_ids) < 2L) {
    stop("Fewer than 2 overlapping sample IDs between `expr` and `clinical`.", call. = FALSE)
  }

  expr_sub <- mat[, common_ids, drop = FALSE]
  clin_sub <- clinical[match(common_ids, clinical$sample_id), , drop = FALSE]
  rownames(clin_sub) <- clin_sub$sample_id

  list(
    cohort_id = cohort_id,
    cancer = cancer,
    expr = expr_sub,
    expr_scale = scale_label,
    clinical = clin_sub,
    qc = list(
      n_samples = ncol(expr_sub),
      n_genes = nrow(expr_sub),
      arms = table(clin_sub$arm_group)
    )
  )
}

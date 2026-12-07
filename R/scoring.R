#' List Curated Urological & Pan-Cancer Signatures
#'
#' Returns the metadata catalog of all 51 curated transcriptomic signatures
#' bundled with \pkg{UroICIbench}, spanning 6 biological axes.
#'
#' @return A `data.frame` with signature IDs, names, biological axes, expected
#'   directions, PMIDs, citations, and gene counts.
#' @export
#' @examples
#' head(list_uro_signatures())
list_uro_signatures <- function() {
  env <- new.env(parent = emptyenv())
  utils::data("uro_signature_catalog", package = "UroICIbench", envir = env)
  env$uro_signature_catalog
}

#' Score Transcriptomic Signatures Across Multiple Algorithms
#'
#' Computes sample-level signature scores for a gene expression matrix using one
#' or more scoring algorithms (`"zscore"`, `"ssgsea"`, `"singscore"`, `"gsva"`).
#'
#' @param expr Numeric matrix of gene expression (HGNC symbols in rows, samples
#'   in columns).
#' @param signatures Optional named list of character vectors (gene sets). If
#'   `NULL`, uses all 51 bundled signatures from [uro_signatures].
#' @param method Character vector specifying one or more scoring methods:
#'   `"zscore"`, `"ssgsea"`, `"singscore"`, `"gsva"`.
#' @param min_genes Minimum number of overlapping genes required to score a
#'   signature (default `2L`).
#' @return A named list of numeric matrices (`signatures x samples`), one per
#'   requested method.
#' @export
#' @examples
#' demo <- load_uro_cohort("mini_demo")
#' sc <- score_signatures(demo$expr, method = "zscore")
#' dim(sc$zscore)
score_signatures <- function(expr,
                             signatures = NULL,
                             method = c("zscore", "ssgsea", "singscore", "gsva"),
                             min_genes = 2L) {
  method <- match.arg(method, several.ok = TRUE)
  mat <- as.matrix(expr)
  storage.mode(mat) <- "numeric"

  if (is.null(signatures)) {
    env <- new.env(parent = emptyenv())
    utils::data("uro_signatures", package = "UroICIbench", envir = env)
    signatures <- env$uro_signatures
  }
  if (!is.list(signatures) || is.null(names(signatures))) {
    stop("`signatures` must be a named list of character vectors.", call. = FALSE)
  }

  out <- list()

  if ("zscore" %in% method) {
    rm <- rowMeans(mat, na.rm = TRUE)
    rsd <- apply(mat, 1L, stats::sd, na.rm = TRUE)
    rsd[is.na(rsd) | rsd == 0] <- NA_real_
    zmat <- (mat - rm) / rsd
    res <- matrix(NA_real_, nrow = length(signatures), ncol = ncol(mat),
                  dimnames = list(names(signatures), colnames(mat)))
    for (nm in names(signatures)) {
      g <- intersect(signatures[[nm]], rownames(zmat))
      if (length(g) >= min_genes) {
        res[nm, ] <- colMeans(zmat[g, , drop = FALSE], na.rm = TRUE)
      }
    }
    out$zscore <- res
  }

  if ("singscore" %in% method) {
    if (!requireNamespace("singscore", quietly = TRUE)) {
      stop("Package 'singscore' is required for method = 'singscore'.", call. = FALSE)
    }
    m_imp <- impute_row_median(mat)
    rk <- singscore::rankGenes(m_imp)
    res <- matrix(NA_real_, nrow = length(signatures), ncol = ncol(m_imp),
                  dimnames = list(names(signatures), colnames(m_imp)))
    for (nm in names(signatures)) {
      g <- intersect(signatures[[nm]], rownames(rk))
      if (length(g) >= min_genes) {
        res[nm, ] <- singscore::simpleScore(rk, upSet = g)$TotalScore
      }
    }
    out$singscore <- res
  }

  for (gm in intersect(c("ssgsea", "gsva"), method)) {
    if (!requireNamespace("GSVA", quietly = TRUE)) {
      stop("Package 'GSVA' is required for method = '", gm, "'.", call. = FALSE)
    }
    m_imp <- impute_row_median(mat[rowMeans(!is.na(mat)) >= 0.8, , drop = FALSE])
    gs_filt <- lapply(signatures, function(g) intersect(g, rownames(m_imp)))
    gs_filt <- gs_filt[lengths(gs_filt) >= min_genes]
    param <- if (gm == "ssgsea") {
      GSVA::ssgseaParam(m_imp, gs_filt, minSize = min_genes, normalize = TRUE)
    } else {
      GSVA::gsvaParam(m_imp, gs_filt, minSize = min_genes)
    }
    gsva_res <- GSVA::gsva(param, verbose = FALSE)
    res <- matrix(NA_real_, nrow = length(signatures), ncol = ncol(m_imp),
                  dimnames = list(names(signatures), colnames(m_imp)))
    common <- intersect(rownames(gsva_res), names(signatures))
    res[common, colnames(gsva_res)] <- gsva_res[common, , drop = FALSE]
    out[[gm]] <- res
  }

  out
}

#' @keywords internal
impute_row_median <- function(mat) {
  if (!anyNA(mat)) return(mat)
  na_rows <- which(rowSums(is.na(mat)) > 0L)
  for (i in na_rows) {
    med <- stats::median(mat[i, ], na.rm = TRUE)
    mat[i, is.na(mat[i, ])] <- if (is.na(med)) 0 else med
  }
  mat
}

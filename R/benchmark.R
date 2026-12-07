#' Evaluate Directional Response ROC-AUC per Signature
#'
#' Computes directional ROC-AUC (`> 0.5` indicates higher signature score
#' predicts objective response `responder == 1`; `< 0.5` indicates inverse
#' association / resistance).
#'
#' @param scores Numeric matrix (`signatures x samples`).
#' @param responder Binary numeric/integer vector (`1` = responder, `0` =
#'   non-responder, `NA` allowed) aligned to `colnames(scores)`.
#' @return A `data.frame` with columns `sig_id`, `n_valid`, `n_resp`, and `auc`.
#' @export
#' @examples
#' demo <- load_uro_cohort("mini_demo")
#' sc <- score_signatures(demo$expr, method = "zscore")$zscore
#' head(eval_response_auc(sc, demo$clinical$responder))
eval_response_auc <- function(scores, responder) {
  if (ncol(scores) != length(responder)) {
    stop("Length of `responder` must match `ncol(scores)`.", call. = FALSE)
  }
  rows <- lapply(rownames(scores), function(sid) {
    v <- as.numeric(scores[sid, ])
    ok <- !is.na(v) & !is.na(responder)
    y <- responder[ok]
    auc_val <- if (sum(ok) >= 12L && length(unique(y)) == 2L) {
      as.numeric(pROC::auc(pROC::roc(y, v[ok], levels = c(0, 1), direction = "<", quiet = TRUE)))
    } else {
      NA_real_
    }
    data.frame(
      sig_id = sid,
      n_valid = sum(ok),
      n_resp = sum(y == 1, na.rm = TRUE),
      auc = auc_val,
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  out[order(abs(out$auc - 0.5), decreasing = TRUE), , drop = FALSE]
}

#' Evaluate Treatment-by-Biomarker Interaction via Cox Regression
#'
#' Core benchmarking engine of \pkg{UroICIbench}. Fits an interaction Cox
#' proportional hazards model (`Surv(time, status) ~ z_score * arm_bin`) across
#' two treatment arms, returning the interaction P-value (`p_interaction`),
#' arm-specific hazard ratios with 95% confidence intervals, and a boolean
#' `direction_reversal` flag (`p_interaction < 0.05` and arm HRs on opposite
#' sides of 1.0).
#'
#' @param scores Numeric matrix (`signatures x samples`).
#' @param clinical `data.frame` aligned with `colnames(scores)` containing
#'   survival time, event status (`1 = event`, `0 = censored`), and arm columns.
#' @param time Character name of survival time column in `clinical`.
#' @param status Character name of survival event column (`1 = event`).
#' @param arm Character name of treatment arm column in `clinical`.
#' @param ref_arm Character label of the reference treatment arm (coded 0).
#' @param alt_arm Character label of the comparator treatment arm (coded 1).
#' @return A `data.frame` ordered by `p_interaction`.
#' @export
#' @examples
#' demo <- load_uro_cohort("mini_demo")
#' sc <- score_signatures(demo$expr, method = "zscore")$zscore
#' res <- eval_treatment_interaction(sc, demo$clinical, ref_arm = "ICI_Mono", alt_arm = "ICI_Combo")
#' head(res)
eval_treatment_interaction <- function(scores,
                                       clinical,
                                       time = "pfs_time",
                                       status = "pfs_event",
                                       arm = "arm_group",
                                       ref_arm = "ICI_Mono",
                                       alt_arm = "ICI_Combo") {
  req_cols <- c(time, status, arm)
  if (!all(req_cols %in% colnames(clinical))) {
    stop("Missing required columns in `clinical`: ", paste(setdiff(req_cols, colnames(clinical)), collapse = ", "), call. = FALSE)
  }
  clinical <- align_clinical(scores, clinical)
  check_endpoint(time, status)
  eligible <- clinical[[arm]] %in% c(ref_arm, alt_arm)
  if ("subcohort" %in% names(clinical) && any(clinical$subcohort %in% "CM-025"))
    eligible <- eligible & clinical$subcohort %in% "CM-025"
  idx <- which(eligible)
  if (length(idx) < 20L) {
    stop("Fewer than 20 samples found across `ref_arm` and `alt_arm`.", call. = FALSE)
  }

  t_vec <- as.numeric(clinical[[time]][idx])
  e_vec <- read_event_column(clinical,status)[idx]
  arm_bin <- ifelse(clinical[[arm]][idx] == alt_arm, 1L, 0L)

  fit_arm_hr <- function(z, tv, ev) {
    ok <- !is.na(z) & !is.na(tv) & !is.na(ev) & tv > 0
    if (sum(ok) < 10L || sum(ev[ok]) < 3L || stats::sd(z[ok]) == 0) {
      return(c(hr = NA_real_, lo = NA_real_, hi = NA_real_))
    }
    fit <- tryCatch(survival::coxph(survival::Surv(tv[ok], ev[ok]) ~ z[ok]), error = function(e) NULL)
    if (is.null(fit)) return(c(hr = NA_real_, lo = NA_real_, hi = NA_real_))
    b <- unname(stats::coef(fit)[1])
    se <- summary(fit)$coefficients[1, "se(coef)"]
    c(hr = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se))
  }

  rows <- lapply(rownames(scores), function(sid) {
    z <- as.numeric(scale(scores[sid, idx]))
    ok <- !is.na(z) & !is.na(t_vec) & !is.na(e_vec) & t_vec > 0
    fit <- tryCatch(
      survival::coxph(survival::Surv(t_vec[ok], e_vec[ok]) ~ z[ok] * arm_bin[ok]),
      error = function(e) NULL
    )
    if (is.null(fit)) return(NULL)
    sm <- summary(fit)$coefficients
    int_row <- nrow(sm)
    beta_int <- as.numeric(sm[int_row, "coef"])
    p_int <- as.numeric(sm[int_row, "Pr(>|z|)"])

    hr_r <- fit_arm_hr(as.numeric(scale(z[ok & arm_bin == 0L])), t_vec[ok & arm_bin == 0L], e_vec[ok & arm_bin == 0L])
    hr_a <- fit_arm_hr(as.numeric(scale(z[ok & arm_bin == 1L])), t_vec[ok & arm_bin == 1L], e_vec[ok & arm_bin == 1L])
    rev_flag <- !is.na(p_int) && p_int < 0.05 && !is.na(hr_r["hr"]) && !is.na(hr_a["hr"]) &&
      ((hr_r["hr"] - 1) * (hr_a["hr"] - 1) < 0)

    data.frame(
      sig_id = sid,
      ref_arm = ref_arm,
      alt_arm = alt_arm,
      n_total = sum(ok),
      hr_ref = unname(hr_r["hr"]),
      hr_ref_lo = unname(hr_r["lo"]),
      hr_ref_hi = unname(hr_r["hi"]),
      hr_alt = unname(hr_a["hr"]),
      hr_alt_lo = unname(hr_a["lo"]),
      hr_alt_hi = unname(hr_a["hi"]),
      beta_interaction = beta_int,
      p_interaction = p_int,
      endpoint = toupper(sub("_time$", "", time)),
      events = sum(e_vec[ok]),
      interaction_HR = exp(beta_int),
      lo = exp(beta_int - 1.96 * sm[int_row, "se(coef)"]),
      hi = exp(beta_int + 1.96 * sm[int_row, "se(coef)"]),
      direction_reversal = isTRUE(rev_flag),
      stringsAsFactors = FALSE
    )
  })

  out <- do.call(rbind, rows)
  if (is.null(out)) stop("No estimable interactions.")
  out$q_contrast <- stats::p.adjust(out$p_interaction, "BH")
  out[order(out$p_interaction), , drop = FALSE]
}


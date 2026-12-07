#' Plot Multi-Arm Treatment-by-Biomarker Interaction Forest Plot
#'
#' Generates a publication-ready \pkg{ggplot2} forest plot comparing arm-specific
#' Cox hazard ratios (HR and 95% CI) for top interaction signatures returned by
#' [eval_treatment_interaction()].
#'
#' @param interaction_df Output `data.frame` from [eval_treatment_interaction()].
#' @param signatures Optional character vector of `sig_id`s to plot. If `NULL`,
#'   plots the top `top_n` signatures by `p_interaction`.
#' @param top_n Integer number of top signatures to display when `signatures` is `NULL`.
#' @return A `ggplot` object.
#' @export
#' @examples
#' demo <- load_uro_cohort("mini_demo")
#' sc <- score_signatures(demo$expr, method = "zscore")$zscore
#' res <- eval_treatment_interaction(sc, demo$clinical)
#' p <- plot_interaction_forest(res, top_n = 8)
plot_interaction_forest <- function(interaction_df, signatures = NULL, top_n = 10L) {
  df <- interaction_df
  if (!is.null(signatures)) {
    df <- df[df$sig_id %in% signatures, , drop = FALSE]
  } else {
    df <- utils::head(df[order(df$p_interaction), , drop = FALSE], top_n)
  }
  if (nrow(df) == 0L) stop("No signatures available to plot.", call. = FALSE)

  ref_lbl <- df$ref_arm[1]
  alt_lbl <- df$alt_arm[1]
  plot_df <- rbind(
    data.frame(sig_id = df$sig_id, arm = ref_lbl, hr = df$hr_ref, lo = df$hr_ref_lo, hi = df$hr_ref_hi, stringsAsFactors = FALSE),
    data.frame(sig_id = df$sig_id, arm = alt_lbl, hr = df$hr_alt, lo = df$hr_alt_lo, hi = df$hr_alt_hi, stringsAsFactors = FALSE)
  )
  plot_df$sig_id <- factor(plot_df$sig_id, levels = rev(unique(df$sig_id)))

  ggplot2::ggplot(
    plot_df,
    ggplot2::aes(x = .data$hr, y = .data$sig_id, xmin = .data$lo, xmax = .data$hi, color = .data$arm)
  ) +
    ggplot2::geom_vline(xintercept = 1, linetype = "dashed", color = "#475569") +
    ggplot2::geom_errorbarh(height = 0.22, position = ggplot2::position_dodge(width = 0.5), linewidth = 0.7) +
    ggplot2::geom_point(size = 2.6, position = ggplot2::position_dodge(width = 0.5)) +
    ggplot2::scale_x_log10() +
    ggplot2::scale_color_manual(values = stats::setNames(c("#2563EB", "#0D9488"), c(ref_lbl, alt_lbl))) +
    ggplot2::labs(
      x = "Cox Hazard Ratio (95% CI, log scale)",
      y = NULL,
      color = "Treatment Arm",
      title = "Treatment x Biomarker Multi-Arm Forest Plot"
    ) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank())
}

#' Plot Cross-Arm Signature Benchmark Heatmap
#'
#' Visualizes a `signatures x arms` matrix of directional AUC or C-index values
#' using a diverging blue-white-red scale centered at `0.50`.
#'
#' @param metric_mat Numeric matrix (`signatures x arms/cohorts`).
#' @param title Plot title.
#' @return A `ggplot` object.
#' @export
#' @examples
#' m <- matrix(c(0.71, 0.74, 0.51, 0.42, 0.68, 0.73), nrow = 2,
#'             dimnames = list(c("IMmotion_Teff", "IMmotion_Angio"),
#'                             c("ICI_Mono", "ICI_Combo", "Targeted")))
#' p <- plot_benchmark_heatmap(m)
plot_benchmark_heatmap <- function(metric_mat, title = "UroICIbench Multi-Arm Benchmark Heatmap") {
  mat <- as.matrix(metric_mat)
  df <- expand.grid(
    sig_id = rownames(mat),
    arm = colnames(mat),
    stringsAsFactors = FALSE
  )
  df$value <- as.numeric(mat)
  df$sig_id <- factor(df$sig_id, levels = rev(rownames(mat)))

  ggplot2::ggplot(df, ggplot2::aes(x = .data$arm, y = .data$sig_id, fill = .data$value)) +
    ggplot2::geom_tile(color = "#E2E8F0", linewidth = 0.5) +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f", .data$value)), size = 3.2) +
    ggplot2::scale_fill_gradient2(low = "#2563EB", mid = "#FFFFFF", high = "#DC2626", midpoint = 0.50, limits = c(0.30, 0.80)) +
    ggplot2::labs(x = NULL, y = NULL, fill = "Score", title = title) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(panel.grid = ggplot2::element_blank())
}


#' Plot descriptive trial evidence by cancer
#' @param cancer Disease cohort.
#' @return A ggplot of observed score associations in the relevant trial.
#' @export
plot_decision_matrix <- function(cancer = c("ccRCC", "BLCA")) {
  cancer <- match.arg(cancer)
  d <- benchmark_table("S5B")
  d <- d[d$trial == if(cancer == "ccRCC") "JAVELIN101" else "IMvigor210", ]
  d <- d[d$signature %in% c("IMmotion_Teff","IMmotion_Angio"), ]
  ggplot2::ggplot(d, ggplot2::aes(.data$signature,.data$HR,colour=.data$arm)) +
    ggplot2::geom_pointrange(ggplot2::aes(ymin=.data$lo,ymax=.data$hi),
                              position=ggplot2::position_dodge(width=.4)) +
    ggplot2::geom_hline(yintercept=1,linetype=2) +
    ggplot2::scale_y_log10() + ggplot2::theme_minimal() +
    ggplot2::labs(x=NULL,y="Within-arm HR per SD",title=paste(d$trial[1],d$endpoint[1]))
}

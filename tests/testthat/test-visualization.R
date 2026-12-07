test_that("publication plotting functions return ggplot objects", {
  demo <- load_uro_cohort("mini_demo")
  sc <- score_signatures(demo$expr, method = "zscore")$zscore
  int_df <- eval_treatment_interaction(sc, demo$clinical)

  p1 <- plot_interaction_forest(int_df, top_n = 6L)
  expect_s3_class(p1, "ggplot")

  m <- matrix(c(0.71, 0.74, 0.51, 0.42, 0.68, 0.73), nrow = 2,
              dimnames = list(c("IMmotion_Teff", "IMmotion_Angio"), c("ICI_Mono", "ICI_Combo", "Targeted")))
  p2 <- plot_benchmark_heatmap(m)
  expect_s3_class(p2, "ggplot")

  p3 <- plot_decision_matrix("ccRCC")
  p4 <- plot_decision_matrix("BLCA")
  expect_s3_class(p3, "ggplot")
  expect_s3_class(p4, "ggplot")
})

test_that("signature scoring, AUC, interaction Cox, and permutation control work", {
  sigs <- list_uro_signatures()
  expect_equal(nrow(sigs), 51L)

  demo <- load_uro_cohort("mini_demo")
  sc <- score_signatures(demo$expr, method = "zscore")
  expect_true("zscore" %in% names(sc))
  expect_equal(nrow(sc$zscore), 51L)
  expect_equal(ncol(sc$zscore), 90L)

  auc_df <- eval_response_auc(sc$zscore, demo$clinical$responder)
  expect_s3_class(auc_df, "data.frame")
  expect_true(all(auc_df$auc >= 0 & auc_df$auc <= 1, na.rm = TRUE))

  int_df <- eval_treatment_interaction(
    scores = sc$zscore,
    clinical = demo$clinical,
    ref_arm = "ICI_Mono",
    alt_arm = "ICI_Combo"
  )
  expect_s3_class(int_df, "data.frame")
  expect_true(all(c("sig_id", "p_interaction", "direction_reversal") %in% colnames(int_df)))

  perm_df <- eval_random_control(demo$expr, demo$clinical, sc$zscore, arm_value = "ICI_Combo", n_perm = 20L, seed = 1L)
  expect_s3_class(perm_df, "data.frame")
  expect_true(all(perm_df$perm_p > 0 & perm_df$perm_p <= 1, na.rm = TRUE))
})

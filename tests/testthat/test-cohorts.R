test_that("cohort listing and loading work cleanly", {
  cohorts <- list_uro_cohorts()
  expect_s3_class(cohorts, "data.frame")
  expect_true("IMmotion150" %in% cohorts$cohort_id)
  expect_true("mini_demo" %in% cohorts$cohort_id)

  demo <- load_uro_cohort("mini_demo")
  expect_true(is.matrix(demo$expr))
  expect_equal(ncol(demo$expr), 90L)
  expect_equal(nrow(demo$clinical), 90L)

  imp <- import_trial_cohort(demo$expr, demo$clinical, "LocalTest", "ccRCC")
  expect_equal(imp$qc$n_samples, 90L)
})

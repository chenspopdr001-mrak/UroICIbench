test_that("source codes and published families are preserved", {
  expect_identical(decode_event(c("0:Not_Progressed","1:Progressed",NA)),c(0L,1L,NA_integer_))
  expect_identical(decode_event(c(0,1),0),c(1L,0L))
  expect_error(decode_event("unknown"))
  expect_true(is.logical(benchmark_table("S4A")$nominal_opposing_slopes))
  expect_equal(sum(benchmark_table("S3")$q_global < .05),19L)
  expect_equal(sum(benchmark_table("S4A")$q_global < .05),0L)
  expect_equal(nrow(pool_trial_pfs()),102L)
})

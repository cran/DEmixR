test_that("select_best_mixture prefers lognormal for lognormal-generated positive data", {
  set.seed(1)
  x <- c(rlnorm(300, 0, 0.5), rlnorm(300, 2, 0.3))
  mix <- select_best_mixture(x, n_runs = 1, NP = 20, itermax = 200, quiet = 0)

  expect_s3_class(mix, "demixr_select")
  expect_identical(mix$best$family, "lognormal")
  expect_output(print(mix), "Preferred family")
})

test_that("select_best_mixture skips the lognormal family for data with non-positive values", {
  set.seed(1)
  x <- c(rnorm(150, -2, 1), rnorm(150, 3, 1))
  mix <- select_best_mixture(x, n_runs = 1, NP = 20, itermax = 200, quiet = 0)

  expect_false("lognormal" %in% names(mix$all))
  expect_identical(mix$best$family, "normal")
})

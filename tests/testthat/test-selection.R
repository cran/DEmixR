sel <- function(x, ...) suppressWarnings(
  select_best_mixture(x, n_runs = 1, NP = 20, itermax = 200, quiet = 0, ...))

test_that("select_best_mixture prefers lognormal for lognormal-generated positive data", {
  set.seed(1)
  x <- c(rlnorm(300, 0, 0.5), rlnorm(300, 2, 0.3))
  mix <- sel(x)

  expect_s3_class(mix, "demixr_select")
  expect_identical(mix$best$family, "lognormal")
  expect_identical(mix$criterion, "BIC")
  expect_output(print(mix), "Preferred family")
})

test_that("select_best_mixture skips the lognormal family for data with non-positive values", {
  set.seed(1)
  x <- c(rnorm(150, -2, 1), rnorm(150, 3, 1))
  mix <- sel(x)

  expect_false("lognormal" %in% names(mix$all))
  expect_identical(mix$best$family, "normal")
  expect_output(print(mix), "not considered")
})

test_that("criterion can be AIC and is reported", {
  set.seed(1)
  x <- c(rlnorm(200, 0, 0.5), rlnorm(100, 2, 0.3))
  mix <- sel(x, criterion = "AIC")
  expect_identical(mix$criterion, "AIC")
  expect_identical(mix$best_family, names(which.min(mix$AICs)))
  expect_output(print(mix), "lowest AIC")
  expect_error(sel(x, criterion = "HQIC"))
})

test_that("defaults of select_best_mixture match those of the fitting functions", {
  fs <- formals(select_best_mixture)
  fc <- formals(DEmixR:::.fit_mix2_core)
  expect_equal(fs$n_runs, fc$n_runs)
  expect_equal(fs$NP, fc$NP)
})

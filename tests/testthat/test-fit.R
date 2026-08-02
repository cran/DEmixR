test_that("fit_norm2 returns a demixr_fit object with correctly named parameters", {
  set.seed(1)
  x <- c(rnorm(150, 0, 1), rnorm(50, 4, 1))
  fit <- fit_norm2(x, n_runs = 1, NP = 20, itermax = 200, quiet = 0)

  expect_s3_class(fit, "demixr_fit")
  expect_identical(names(fit$par), c("p", "m1", "s1", "m2", "s2"))
  expect_true(is.finite(fit$logLik))
  expect_true(fit$par[["m1"]] <= fit$par[["m2"]])
})

test_that("fit_norm2 recovers well-separated components approximately", {
  set.seed(42)
  x <- c(rnorm(400, 0, 1), rnorm(400, 8, 1))
  fit <- fit_norm2(x, n_runs = 2, NP = 40, itermax = 500, quiet = 0)

  expect_equal(fit$par[["m1"]], 0, tolerance = 1)
  expect_equal(fit$par[["m2"]], 8, tolerance = 1)
  expect_equal(fit$par[["p"]], 0.5, tolerance = 0.15)
})

test_that("fit_lognorm2 returns a demixr_fit object and rejects non-positive data", {
  set.seed(1)
  x <- c(rlnorm(150, 0, 0.5), rlnorm(50, 2, 0.3))
  fit <- fit_lognorm2(x, n_runs = 1, NP = 20, itermax = 200, quiet = 0)

  expect_s3_class(fit, "demixr_fit")
  expect_identical(fit$family, "lognormal")
  expect_error(fit_lognorm2(c(-1, 1, 2), n_runs = 1), "must be >0")
})

test_that("fit_norm2 rejects non-numeric or NA input", {
  expect_error(fit_norm2(c("a", "b")), "numeric")
  expect_error(fit_norm2(c(1, 2, NA)), "NA")
})

test_that("print, summary, and plot methods work on a demixr_fit object", {
  set.seed(1)
  x <- c(rnorm(150, 0, 1), rnorm(50, 4, 1))
  fit <- fit_norm2(x, n_runs = 1, NP = 20, itermax = 200, quiet = 0)

  expect_output(print(fit), "Two-component normal mixture")
  s <- summary(fit)
  expect_s3_class(s, "summary.demixr_fit")
  expect_output(print(s), "logLik")

  pdf(NULL)
  on.exit(dev.off())
  expect_silent(plot(fit))
})

quick_fit <- function(x, ...) suppressWarnings(
  fit_norm2(x, n_runs = 1, NP = 20, itermax = 200, quiet = 0, ...))

test_that("fit_norm2 returns a demixr_fit object with correctly named parameters", {
  set.seed(1)
  x <- c(rnorm(150, 0, 1), rnorm(50, 4, 1))
  fit <- quick_fit(x)

  expect_s3_class(fit, "demixr_fit")
  expect_identical(names(fit$par), c("p", "m1", "s1", "m2", "s2"))
  expect_true(is.finite(fit$logLik))
  expect_true(fit$par[[ "m1" ]] <= fit$par[[ "m2" ]])
  expect_true(fit$source %in% c("DEoptim", "DEoptim_nolocal", "par_init"))
  expect_length(fit$de_logLik, 1)
  expect_equal(fit$settings$n_runs, 1)
})

test_that("fit_norm2 recovers well-separated components approximately", {
  set.seed(42)
  x <- c(rnorm(400, 0, 1), rnorm(400, 8, 1))
  fit <- suppressWarnings(fit_norm2(x, n_runs = 2, NP = 40, itermax = 500, quiet = 0))

  expect_equal(fit$par[["m1"]], 0, tolerance = 1)
  expect_equal(fit$par[["m2"]], 8, tolerance = 1)
  expect_equal(fit$par[["p"]], 0.5, tolerance = 0.15)
  expect_equal(fit$convergence, 0L)
})

test_that("fit_lognorm2 returns a demixr_fit object and rejects non-positive data", {
  set.seed(1)
  x <- c(rlnorm(150, 0, 0.5), rlnorm(50, 2, 0.3))
  fit <- suppressWarnings(fit_lognorm2(x, n_runs = 1, NP = 20, itermax = 200, quiet = 0))

  expect_s3_class(fit, "demixr_fit")
  expect_identical(fit$family, "lognormal")
  expect_error(fit_lognorm2(c(-1, 1, 2), n_runs = 1), "must be >0")
})

test_that("no seed argument is provided; set.seed() before the call gives reproducible fits", {
  x <- c(rnorm(100, 0, 1), rnorm(50, 4, 1))
  set.seed(10); f1 <- quick_fit(x)
  set.seed(10); f2 <- quick_fit(x)
  expect_identical(f1$par, f2$par)
  expect_false("seed" %in% names(formals(fit_norm2)))
  expect_false("seed" %in% names(formals(DEmixR:::.fit_mix2_core)))
})

test_that("print, summary, and plot methods work on a demixr_fit object", {
  set.seed(1)
  x <- c(rnorm(150, 0, 1), rnorm(50, 4, 1))
  fit <- quick_fit(x)

  expect_output(print(fit), "Two-component normal mixture")
  expect_output(print(fit), "Likelihood: exact")
  s <- summary(fit)
  expect_s3_class(s, "summary.demixr_fit")
  expect_output(print(s), "logLik")

  pdf(NULL)
  on.exit(dev.off())
  expect_silent(plot(fit))
  expect_silent(plot(fit, which = "pit"))
  expect_silent(plot(fit, which = "qq"))
  expect_error(plot(fit, which = "nonsense"))
})

test_that("lognormal fit can be plotted with all views", {
  set.seed(2)
  x <- c(rlnorm(120, 0, 0.5), rlnorm(60, 2, 0.3))
  fit <- suppressWarnings(fit_lognorm2(x, n_runs = 1, NP = 20, itermax = 200, quiet = 0))
  pdf(NULL); on.exit(dev.off())
  expect_silent(plot(fit, which = "pit"))
  expect_silent(plot(fit, which = "qq"))
})


test_that("a non-converged L-BFGS-B refinement is not accepted", {
  set.seed(1)
  x <- c(rnorm(100, 0, 1), rnorm(50, 4, 1))
  testthat::local_mocked_bindings(
    .local_refine = function(start, loglik_fn, x, lower, upper, ...)
      list(ok = FALSE, par = start, logLik = NA_real_, convergence = 52L,
           message = "ERROR: ABNORMAL_TERMINATION_IN_LNSRCH"))
  expect_warning(
    fit <- fit_norm2(x, n_runs = 1, NP = 50, itermax = 100, quiet = 0),
    "did not converge")
  expect_identical(fit$source, "DEoptim_nolocal")
  expect_true(is.na(fit$convergence))
  expect_identical(fit$local_convergence, 52L)
  expect_output(suppressWarnings(print(fit)), "did not converge")
})

test_that(".local_refine reports a non-zero code when the iteration limit is hit", {
  set.seed(1)
  x <- c(rnorm(100, 0, 1), rnorm(50, 4, 1))
  b <- mix2_bounds(x, "normal")
  lf <- function(p, x) DEmixR:::.mix_loglik(p, x, "normal")
  r <- DEmixR:::.local_refine(c(0.5, -1, 3, 6, 3), lf, x, b$lower, b$upper, maxit = 1L)
  expect_false(r$ok)
  expect_true(r$convergence != 0)
})

test_that("par_init candidate can be supplied and is validated", {
  set.seed(1)
  x <- c(rnorm(150, 0, 1), rnorm(50, 4, 1))
  fit <- quick_fit(x, par_init = c(0.7, 0, 1, 4, 1))
  expect_s3_class(fit, "demixr_fit")
  expect_error(quick_fit(x, par_init = c(1, 2)), "length 5")
})

test_that("scale_ratio is validated, enforced approximately, and logLik stays exact", {
  set.seed(1)
  x <- c(rnorm(200, 0, 2), 40)                    # an outlier tempts a narrow component
  expect_error(quick_fit(x, scale_ratio = 1), "scale_ratio")
  expect_error(quick_fit(x, scale_ratio = -0.1), "scale_ratio")
  set.seed(1)
  fit <- suppressWarnings(fit_norm2(x, n_runs = 2, NP = 50, itermax = 500, quiet = 0,
                                    scale_ratio = 0.3))
  s <- fit$par[c("s1", "s2")]
  expect_gte(min(s) / max(s), 0.3 - 0.01)
  expect_equal(fit$scale_ratio, 0.3)
  expect_equal(fit$logLik, DEmixR:::.mix_loglik(fit$par, x, "normal"))
  expect_output(print(fit), "Constraint")
})

test_that(".ratio_penalty is zero inside the feasible region", {
  expect_equal(DEmixR:::.ratio_penalty(c(.5, 0, 1, 1, 0.5), 0.3, 100), 0)
  expect_gt(DEmixR:::.ratio_penalty(c(.5, 0, 1, 1, 0.1), 0.3, 100), 0)
  expect_equal(DEmixR:::.ratio_penalty(c(.5, 0, 1, 1, 0.1), 0, 100), 0)
})

test_that("parallelType = 1 can evaluate the mixture objective on workers", {
  skip_if_not_installed("parallelly")
  skip_if_not_installed("DEoptim")
  set.seed(123)
  x <- c(rnorm(40, 0, 1), rnorm(10, 3, 0.7))
  expect_no_error(
    fit_norm2(x, n_runs = 1, NP = 10, itermax = 5,
              quiet = 0, parallelType = 1)
  )
})

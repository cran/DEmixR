mk <- function() {
  set.seed(1)
  x <- c(rnorm(150, 0, 1), rnorm(50, 4, 1))
  suppressWarnings(fit_norm2(x, n_runs = 1, NP = 20, itermax = 200, quiet = 0))
}

test_that("bootstrap_mix2 returns a demixr_boot object with sane CIs", {
  fit <- mk()
  boot <- bootstrap_mix2(fit, B = 20, quiet = 0)

  expect_s3_class(boot, "demixr_boot")
  expect_identical(colnames(boot$ci), c("p", "m1", "s1", "m2", "s2"))
  expect_true(all(boot$ci["2.5%", ] <= boot$ci["97.5%", ]))
  expect_identical(boot$refit, "local")
  expect_equal(boot$n_success + boot$n_failed, 20)
  expect_output(print(boot), "Bootstrap")
  expect_output(print(boot), "global")
})

test_that("bootstrap_mix2 accepts explicit x/par/family instead of a fit object", {
  fit <- mk()
  boot <- bootstrap_mix2(x = fit$data, par = fit$par, family = "normal", B = 10, quiet = 0)
  expect_s3_class(boot, "demixr_boot")
})

test_that("center chooses median or mean, and both are always returned", {
  fit <- mk()
  set.seed(5); b1 <- bootstrap_mix2(fit, B = 20, quiet = 0)
  set.seed(5); b2 <- bootstrap_mix2(fit, B = 20, quiet = 0, center = "mean")
  expect_equal(b1$central, b1$median)
  expect_equal(b2$central, b2$mean)
  expect_equal(b1$mean, b2$mean)
})

test_that("no seed argument is provided; set.seed() before the call reproduces the bootstrap", {
  fit <- mk()
  set.seed(11); a <- bootstrap_mix2(fit, B = 15, quiet = 0)
  set.seed(11); b <- bootstrap_mix2(fit, B = 15, quiet = 0)
  expect_identical(a$ci, b$ci)
  expect_false("seed" %in% names(formals(bootstrap_mix2)))
})

test_that("nonparametric bootstrap and lognormal family work", {
  set.seed(3)
  x <- c(rlnorm(120, 0, 0.4), rlnorm(60, 1.8, 0.3))
  fit <- suppressWarnings(fit_lognorm2(x, n_runs = 1, NP = 20, itermax = 200, quiet = 0))
  set.seed(1)
  b <- bootstrap_mix2(fit, B = 12, parametric = FALSE, quiet = 0)
  expect_s3_class(b, "demixr_boot")
  expect_false(b$parametric)
  expect_identical(b$family, "lognormal")
})

test_that("refit = 'de' repeats the global search for each replicate", {
  fit <- mk()
  set.seed(1)
  b <- bootstrap_mix2(fit, B = 4, quiet = 0, refit = "de",
                      de_control = list(NP = 20, itermax = 100))
  expect_identical(b$refit, "de")
  expect_gte(b$n_success, 2)
  expect_output(print(b), "refit: de")
})

test_that("non-converged bootstrap refits are dropped and counted", {
  fit <- mk()
  testthat::local_mocked_bindings(
    .local_refine = function(start, loglik_fn, x, lower, upper, ...) {
      bad <- runif(1) < 0.5
      list(ok = !bad, par = start, logLik = 0, convergence = if (bad) 52L else 0L,
           message = "")
    })
  set.seed(9)
  expect_warning(b <- bootstrap_mix2(fit, B = 40, quiet = 0), "converged")
  expect_gt(b$n_failed, 0)
  expect_equal(nrow(b$ests_clean), b$n_success)
})

test_that("bootstrap_mix2 checks its input", {
  expect_error(bootstrap_mix2(), "Provide fit")
  fit <- mk()
  expect_error(bootstrap_mix2(x = fit$data, par = fit$par[1:3], family = "normal", B = 5),
               "length 5")
  expect_error(bootstrap_mix2(fit, B = 1), "at least 2")
})

test_that("bootstrap inherits scale_ratio from the fit", {
  fit <- mk()
  fit$scale_ratio <- 0.2
  set.seed(3)
  b <- bootstrap_mix2(fit, B = 8, quiet = 0)
  expect_s3_class(b, "demixr_boot")
})

test_that("bootstrap_mix2 returns a demixr_boot object with sane CIs", {
  set.seed(1)
  x <- c(rnorm(150, 0, 1), rnorm(50, 4, 1))
  fit <- fit_norm2(x, n_runs = 1, NP = 20, itermax = 200, quiet = 0)
  boot <- bootstrap_mix2(fit, B = 20, quiet = 0)

  expect_s3_class(boot, "demixr_boot")
  expect_identical(colnames(boot$ci), c("p", "m1", "s1", "m2", "s2"))
  expect_true(all(boot$ci["2.5%", ] <= boot$ci["97.5%", ]))
  expect_output(print(boot), "Bootstrap")
})

test_that("bootstrap_mix2 accepts explicit x/par/family instead of a fit object", {
  set.seed(1)
  x <- c(rnorm(150, 0, 1), rnorm(50, 4, 1))
  fit <- fit_norm2(x, n_runs = 1, NP = 20, itermax = 200, quiet = 0)
  boot <- bootstrap_mix2(x = x, par = fit$par, family = "normal", B = 10, quiet = 0)

  expect_s3_class(boot, "demixr_boot")
})

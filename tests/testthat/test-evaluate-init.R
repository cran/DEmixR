test_that("evaluate_init succeeds from a reasonable starting point", {
  set.seed(1)
  x <- c(rnorm(150, 0, 1), rnorm(50, 4, 1))
  ev <- evaluate_init(par_init = c(0.7, 0, 1, 4, 1), x = x, family = "normal")

  expect_true(ev$success)
  expect_length(ev$par, 5)
  expect_equal(ev$convergence, 0)
  expect_true(ev$par[2] <= ev$par[4])
})

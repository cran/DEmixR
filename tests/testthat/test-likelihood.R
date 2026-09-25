manual_ll <- function(par, x, family = "normal") {
  d <- if (family == "normal") dnorm else dlnorm
  sum(log(par[1] * d(x, par[2], par[3]) + (1 - par[1]) * d(x, par[4], par[5])))
}

test_that("exact log-likelihood agrees with the direct formula in benign cases", {
  set.seed(1)
  x <- c(rnorm(100, 0, 1), rnorm(50, 4, 1)); par <- c(0.6, 0, 1, 4, 1)
  expect_equal(DEmixR:::.mix_loglik(par, x, "normal"), manual_ll(par, x))
  y <- exp(x)
  expect_equal(DEmixR:::.mix_loglik(par, y, "lognormal"), manual_ll(par, y, "lognormal"))
  expect_equal(DEmixR:::loglik_norm(par, x), manual_ll(par, x))
  expect_equal(DEmixR:::loglik_lognorm(par, y), manual_ll(par, y, "lognormal"))
})


test_that("invalid parameters give the finite sentinel value", {
  x <- c(0, 1, 2)
  expect_equal(DEmixR:::.mix_loglik(c(0, 0, 1, 1, 1), x, "normal"), -1e12)
  expect_equal(DEmixR:::.mix_loglik(c(1, 0, 1, 1, 1), x, "normal"), -1e12)
  expect_equal(DEmixR:::.mix_loglik(c(0.5, 0, 0, 1, 1), x, "normal"), -1e12)
  expect_equal(DEmixR:::.mix_loglik(c(0.5, 0, NA, 1, 1), x, "normal"), -1e12)
})

test_that("order_components enforces m1 <= m2 and swaps p accordingly", {
  ordered <- DEmixR:::order_components(c(0.3, 5, 1, 1, 2))
  expect_true(ordered[2] <= ordered[4])
  expect_equal(ordered[1], 0.7)
})

test_that("fit diagnostics flag boundary solutions and tiny components", {
  set.seed(1)
  x <- c(rnorm(200), 40)
  b <- mix2_bounds(x, "normal")
  par <- c(0.999, 0, 1, 40, b$lower[["s2"]])       # spike on the outlier, scale on bound
  d <- DEmixR:::.diagnose_fit(par, x, "normal", b$lower, b$upper, 5)
  expect_true(d$suspect)
  expect_true(any(grepl("lower bound", d$messages)))
  expect_true(any(grepl("expected size", d$messages)))
  ok <- c(0.5, 0, 1, 40, 5)
  x2 <- c(rnorm(100), rnorm(100, 5, 5))
  b2 <- mix2_bounds(x2, "normal")
  d2 <- DEmixR:::.diagnose_fit(c(0.5, 0, 1, 5, 5), x2, "normal", b2$lower, b2$upper, 5)
  expect_false(d2$suspect)
})

test_that("a narrow component nested in a wide one is not flagged as tiny", {
  set.seed(123)
  x <- c(rnorm(1700, 1.2, 2), rnorm(300, 3.3, 0.6))
  b <- mix2_bounds(x, "normal")
  d <- DEmixR:::.diagnose_fit(c(0.85, 1.2, 2, 3.3, 0.6), x, "normal", b$lower, b$upper, 5)
  expect_false(d$suspect)
  expect_equal(unname(d$comp_n[2]), 300, tolerance = 0.1)
})

test_that("mixture CDF and quantile are consistent", {
  par <- c(0.3, -1, 0.5, 2, 1)
  q <- DEmixR:::.mix_quantile(c(0.05, 0.5, 0.95), par, "normal")
  expect_equal(DEmixR:::.mix_cdf(q, par, "normal"), c(0.05, 0.5, 0.95), tolerance = 1e-3)
  ql <- DEmixR:::.mix_quantile(c(0.1, 0.9), par, "lognormal")
  expect_equal(DEmixR:::.mix_cdf(ql, par, "lognormal"), c(0.1, 0.9), tolerance = 1e-3)
})

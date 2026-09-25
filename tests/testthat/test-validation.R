test_that("fit_norm2 rejects non-numeric, NA and infinite input", {
  expect_error(fit_norm2(c("a", "b")), "numeric")
  expect_error(fit_norm2(c(1, 2, NA)), "NA")
  expect_error(fit_norm2(c(rnorm(50), Inf)), "infinite")
  expect_error(fit_norm2(c(rnorm(50), NaN)), "NaN")
})

test_that("too few observations and (near-)constant data are rejected", {
  expect_error(fit_norm2(1.5), "at least 10")
  expect_error(fit_norm2(c(1, 2, 3)), "at least 10")
  expect_error(fit_norm2(rep(1, 100)), "zero variance")
  expect_error(fit_norm2(rep(c(1, 2), 50)), "3 distinct")
  expect_error(fit_lognorm2(rep(5, 100)), "zero variance")
  expect_error(select_best_mixture(rep(1, 100)), "zero variance")
})

test_that("small samples give a warning", {
  set.seed(1)
  x <- rnorm(20)
  w <- testthat::capture_warnings(fit_norm2(x, n_runs = 1, NP = 20, itermax = 50, quiet = 0))
  expect_true(any(grepl("small", w)))
})

test_that("user bounds are validated", {
  set.seed(1)
  x <- rnorm(100)
  ok <- mix2_bounds(x, "normal")
  expect_error(fit_norm2(x, lower = c(0, 0), upper = c(1, 1)), "length 5")
  expect_error(fit_norm2(x, lower = rep(1, 5), upper = rep(0, 5)), "smaller")
  expect_error(fit_norm2(x, lower = ok$lower, upper = replace(ok$upper, 1, 1.5)), "inside")
  expect_error(fit_norm2(x, lower = replace(ok$lower, 3, 0), upper = ok$upper), "positive")
  expect_error(fit_norm2(x, scale_range = c(2, 1)), "scale_range")
  expect_error(fit_norm2(x, p_range = c(0, 0.5)), "p_range")
})

test_that("evaluate_init validates its input", {
  set.seed(1)
  x <- rnorm(100)
  expect_error(evaluate_init(c(0.5, 0), x, "normal"), "length 5")
  expect_error(evaluate_init(c(0.5, 0, 1, 1, 1), c(x, Inf), "normal"), "infinite")
})

test_that("mix2_bounds follows the documented rule and has no median restriction", {
  set.seed(1)
  x <- c(rnorm(150, 0, 1), rnorm(50, 4, 1))
  b <- mix2_bounds(x, "normal"); sx <- sd(x)
  expect_equal(unname(b$lower), c(0.001, min(x) - 2 * sx, sx / 10, min(x), sx / 10))
  expect_equal(unname(b$upper), c(0.999, max(x), sx * 10, max(x) + 2 * sx, sx * 10))
  expect_gt(b$upper[["m1"]], median(x))
  expect_lt(b$lower[["m2"]], median(x))

  y <- exp(x); ly <- log(y); sy <- sd(ly)
  bl <- mix2_bounds(y, "lognormal")
  expect_equal(unname(bl$lower), c(0.001, min(ly) - 2, sy / 10, min(ly), sy / 10))
  expect_equal(unname(mix2_bounds(x, "normal", scale_range = c(0.2, 5))$lower[3]), sx * 0.2)
  expect_error(mix2_bounds(-y, "lognormal"), ">0")
})

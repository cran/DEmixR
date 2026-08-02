test_that("evaluate_init succeeds from a reasonable starting point", {
  set.seed(1)
  x <- c(rnorm(150, 0, 1), rnorm(50, 4, 1))
  ev <- evaluate_init(par_init = c(0.7, 0, 1, 4, 1), x = x, family = "normal")

  expect_true(ev$success)
  expect_length(ev$par, 5)
})

test_that("order_components enforces m1 <= m2 and swaps p accordingly", {
  ordered <- DEmixR:::order_components(c(0.3, 5, 1, 1, 2))
  expect_true(ordered[2] <= ordered[4])
  expect_equal(ordered[1], 0.7)
})

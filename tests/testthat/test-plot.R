test_that("prelim_plots runs without error and honors col_density = NA", {
  set.seed(1)
  x <- c(rnorm(150, 0, 1), rnorm(50, 4, 1))
  pdf(NULL)
  on.exit(dev.off())

  # Default: histogram with a kernel-density overlay
  expect_silent(prelim_plots(x, "hist"))
  # Density curve suppressed when col_density = NA
  expect_silent(prelim_plots(x, "hist", col_density = NA))
  # Multi-panel request also works
  expect_silent(prelim_plots(x, c("hist", "qq"), hist_bins = 15))
})

test_that("col_density = NA drops the density curve and retitles the histogram", {
  set.seed(1)
  x <- c(rnorm(150, 0, 1), rnorm(50, 4, 1))
  pdf(NULL)
  on.exit(dev.off())

  captured <- new.env()
  captured$lines_called <- FALSE
  fake_hist  <- function(x, ..., main = NULL) { captured$main <- main; invisible(NULL) }
  fake_lines <- function(...)                 { captured$lines_called <- TRUE; invisible(NULL) }

  # hist() and lines() are imported into DEmixR's namespace, so they can be
  # mocked here (testthat edition 3).
  local_mocked_bindings(hist = fake_hist, lines = fake_lines)

  # With a density color: title mentions the density, and lines() is called.
  prelim_plots(x, "hist", col_density = "darkorange")
  expect_identical(captured$main, "Histogram with density")
  expect_true(captured$lines_called)

  # With col_density = NA: title is just "Histogram" and lines() is NOT called.
  captured$lines_called <- FALSE
  prelim_plots(x, "hist", col_density = NA)
  expect_identical(captured$main, "Histogram")
  expect_false(captured$lines_called)
})

test_that("the P-P points depend on the data", {
  set.seed(1)
  n <- 200
  pn <- DEmixR:::.pp_points(rnorm(n)); pe <- DEmixR:::.pp_points(rexp(n))
  expect_lt(max(abs(pn$y - pn$x)), 0.1)      # a normal sample follows the diagonal
  expect_gt(max(abs(pe$y - pe$x)), 0.05)     # an exponential sample does not
  expect_gt(max(abs(pn$y - pe$y)), 0.05)
})

test_that("pp and log panels draw and log panels require positive data", {
  set.seed(1)
  pdf(NULL); on.exit(dev.off())
  expect_silent(prelim_plots(rnorm(50), "pp"))
  expect_silent(prelim_plots(exp(rnorm(50)), c("logqq", "logpp")))
  expect_error(prelim_plots(c(-1, 1, 2), "logqq"), "positive")
  expect_error(prelim_plots(c(-1, 1, 2), "logpp"), "positive")
})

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

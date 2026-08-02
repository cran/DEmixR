# ---------- S3 methods for demixr_fit ----------

#' Print a fitted DEmixR mixture model
#'
#' @param x an object of class \code{demixr_fit}, as returned by
#'   \code{\link{fit_norm2}} or \code{\link{fit_lognorm2}}
#' @param digits number of significant digits to print
#' @param ... further arguments passed to or from other methods (currently unused)
#' @return \code{x}, invisibly
#' @export
#' @method print demixr_fit
#' @examples
#' set.seed(1)
#' x <- c(rnorm(150, 0, 1), rnorm(50, 4, 1))
#' fit <- fit_norm2(x, n_runs = 1, NP = 20, itermax = 200, quiet = 0)
#' print(fit)
print.demixr_fit <- function(x, digits = 4, ...) {
  conv_ok <- !is.na(x$convergence) && x$convergence == 0
  cat(sprintf("Two-component %s mixture (DEmixR)\n", x$family))
  cat(sprintf("Convergence: %s\n",
              if (conv_ok) "successful" else paste0("code ", x$convergence)))
  cat("\nParameter estimates:\n")
  print(round(x$par, digits))
  cat(sprintf("\nlogLik = %.*f   AIC = %.*f   BIC = %.*f\n",
              digits, x$logLik, digits, x$AIC, digits, x$BIC))
  invisible(x)
}

#' Summarize a fitted DEmixR mixture model
#'
#' @param object an object of class \code{demixr_fit}
#' @param ... further arguments passed to or from other methods (currently unused)
#' @return an object of class \code{summary.demixr_fit}: a list holding the
#'   per-component weight/location/scale table together with the family,
#'   sample size, log-likelihood, AIC, BIC, and convergence code. Has a
#'   \code{print} method.
#' @export
#' @method summary demixr_fit
#' @examples
#' set.seed(1)
#' x <- c(rnorm(150, 0, 1), rnorm(50, 4, 1))
#' fit <- fit_norm2(x, n_runs = 1, NP = 20, itermax = 200, quiet = 0)
#' summary(fit)
summary.demixr_fit <- function(object, ...) {
  p <- object$par
  comp <- data.frame(
    component = c(1, 2),
    weight = c(p[["p"]], 1 - p[["p"]]),
    location = c(p[["m1"]], p[["m2"]]),
    scale = c(p[["s1"]], p[["s2"]])
  )
  out <- list(family = object$family, n = length(object$data), components = comp,
              logLik = object$logLik, AIC = object$AIC, BIC = object$BIC,
              convergence = object$convergence)
  class(out) <- "summary.demixr_fit"
  out
}

#' Print a summary of a fitted DEmixR mixture model
#'
#' @param x an object of class \code{summary.demixr_fit}, as returned by
#'   \code{\link{summary.demixr_fit}}
#' @param digits number of significant digits to print
#' @param ... further arguments passed to or from other methods (currently unused)
#' @return \code{x}, invisibly
#' @export
#' @method print summary.demixr_fit
#' @examples
#' set.seed(1)
#' x <- c(rnorm(150, 0, 1), rnorm(50, 4, 1))
#' fit <- fit_norm2(x, n_runs = 1, NP = 20, itermax = 200, quiet = 0)
#' print(summary(fit))
print.summary.demixr_fit <- function(x, digits = 4, ...) {
  cat(sprintf("Two-component %s mixture fitted to n = %d observations\n\n",
              x$family, x$n))
  print(round(x$components, digits), row.names = FALSE)
  cat(sprintf("\nlogLik = %.*f, AIC = %.*f, BIC = %.*f\n",
              digits, x$logLik, digits, x$AIC, digits, x$BIC))
  invisible(x)
}

#' Plot a fitted DEmixR mixture model over a histogram of the data
#'
#' @param x an object of class \code{demixr_fit}
#' @param hist_bins number of histogram bins
#' @param col_hist histogram fill color
#' @param col_total color of the fitted overall mixture density
#' @param col_comp1 color of the first fitted component density
#' @param col_comp2 color of the second fitted component density
#' @param ... further arguments passed to \code{\link[graphics]{hist}}
#' @return no return value, called for side effects (generating a plot)
#' @export
#' @method plot demixr_fit
#' @importFrom graphics curve legend
#' @examples
#' set.seed(1)
#' x <- c(rnorm(150, 0, 1), rnorm(50, 4, 1))
#' fit <- fit_norm2(x, n_runs = 1, NP = 20, itermax = 200, quiet = 0)
#' plot(fit)
plot.demixr_fit <- function(x, hist_bins = 60, col_hist = "gray85",
                            col_total = "black", col_comp1 = "steelblue",
                            col_comp2 = "firebrick", ...) {
  d <- x$data; p <- x$par
  dens_fn <- if (x$family == "lognormal") dlnorm else dnorm
  hist(d, breaks = hist_bins, col = col_hist, freq = FALSE,
       main = sprintf("Fitted two-component %s mixture", x$family),
       xlab = "x", ...)
  curve(p[["p"]] * dens_fn(xx, p[["m1"]], p[["s1"]]) +
          (1 - p[["p"]]) * dens_fn(xx, p[["m2"]], p[["s2"]]),
        add = TRUE, col = col_total, lwd = 2, n = 500,
        from = min(d), to = max(d), xname = "xx")
  curve(p[["p"]] * dens_fn(xx, p[["m1"]], p[["s1"]]), add = TRUE,
        col = col_comp1, lty = 2, lwd = 2, n = 500,
        from = min(d), to = max(d), xname = "xx")
  curve((1 - p[["p"]]) * dens_fn(xx, p[["m2"]], p[["s2"]]), add = TRUE,
        col = col_comp2, lty = 2, lwd = 2, n = 500,
        from = min(d), to = max(d), xname = "xx")
  legend("topright", bty = "n", lwd = 2, lty = c(1, 2, 2),
         col = c(col_total, col_comp1, col_comp2),
         legend = c("Mixture", "Component 1", "Component 2"))
}

# ---------- S3 methods for demixr_boot ----------

#' Print bootstrap results from a DEmixR mixture fit
#'
#' @param x an object of class \code{demixr_boot}, as returned by
#'   \code{\link{bootstrap_mix2}}
#' @param digits number of significant digits to print
#' @param ... further arguments passed to or from other methods (currently unused)
#' @return \code{x}, invisibly
#' @export
#' @method print demixr_boot
#' @examples
#' \donttest{
#' set.seed(1)
#' x <- c(rnorm(150, 0, 1), rnorm(50, 4, 1))
#' fit <- fit_norm2(x, n_runs = 1, NP = 20, itermax = 200, quiet = 0)
#' boot <- bootstrap_mix2(fit, B = 20, quiet = 0)
#' print(boot)
#' }
print.demixr_boot <- function(x, digits = 4, ...) {
  cat(sprintf("Bootstrap for a two-component %s mixture (B = %d, %d successful)\n\n",
              x$family, x$B, x$n_success))
  tab <- rbind(central = x$central, x$ci)
  print(round(tab, digits))
  invisible(x)
}

# ---------- S3 methods for demixr_select ----------

#' Print model-selection results from DEmixR
#'
#' @param x an object of class \code{demixr_select}, as returned by
#'   \code{\link{select_best_mixture}}
#' @param digits number of significant digits to print
#' @param ... further arguments passed to or from other methods (currently unused)
#' @return \code{x}, invisibly
#' @export
#' @method print demixr_select
#' @examples
#' \donttest{
#' set.seed(1)
#' x <- c(rnorm(150, 0, 1), rnorm(50, 4, 1))
#' mix <- select_best_mixture(x, n_runs = 1, NP = 20, itermax = 200, quiet = 0)
#' print(mix)
#' }
print.demixr_select <- function(x, digits = 4, ...) {
  cat("DEmixR model selection\n\n")
  print(round(x$BICs, digits))
  cat(sprintf("\nPreferred family (lowest BIC): %s\n", x$best_family))
  invisible(x)
}

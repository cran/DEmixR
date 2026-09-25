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
  cat(sprintf("Two-component %s mixture (DEmixR)\n", x$family))
  src <- x$source %||% "DEoptim"
  if (identical(src, "DEoptim_nolocal")) {
    cat("Convergence: DE solution returned (L-BFGS-B refinement did not converge)\n")
  } else {
    conv_ok <- !is.na(x$convergence) && x$convergence == 0
    cat(sprintf("Convergence: %s\n",
                if (conv_ok) "successful" else paste0("code ", x$convergence)))
  }
  cat("Likelihood: exact; best solution found within the parameter bounds\n")
  if ((x$scale_ratio %||% 0) > 0)
    cat(sprintf("Constraint: min(s1, s2) / max(s1, s2) >= %g (quadratic penalty)\n", x$scale_ratio))
  cat("\nParameter estimates:\n")
  print(round(x$par, digits))
  cat(sprintf("\nlogLik = %.*f   AIC = %.*f   BIC = %.*f\n",
              digits, x$logLik, digits, x$AIC, digits, x$BIC))
  if (!is.null(x$diagnostics) && length(x$diagnostics$messages) > 0) {
    cat("\nNotes:\n")
    for (m in x$diagnostics$messages) cat(" - ", m, "\n", sep = "")
  }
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
              convergence = object$convergence, source = object$source,
              comp_n = object$diagnostics$comp_n,
              notes = object$diagnostics$messages)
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
  if (!is.null(x$comp_n))
    cat(sprintf("Expected observations per component (sum of posterior probabilities): %.1f / %.1f\n",
                x$comp_n[[1]], x$comp_n[[2]]))
  for (m in x$notes) cat("Note: ", m, "\n", sep = "")
  invisible(x)
}

#' Plot a fitted DEmixR mixture model
#'
#' Three views of a fitted mixture: the fitted density over a histogram
#' (\code{which = "density"}, default), the histogram of the probability
#' integral transform (\code{"pit"}; approximately uniform when the fitted
#' mixture describes the data; the fit is evaluated on the same data it was
#' estimated from), and a Q-Q plot of the data against the quantiles of the
#' fitted mixture (\code{"qq"}).
#'
#' @param x an object of class \code{demixr_fit}
#' @param hist_bins number of histogram bins
#' @param col_hist histogram fill color
#' @param col_total color of the fitted overall mixture density
#' @param col_comp1 color of the first fitted component density
#' @param col_comp2 color of the second fitted component density
#' @param which \code{"density"} (default), \code{"pit"} or \code{"qq"}
#' @param ... further arguments passed to \code{\link[graphics]{hist}}
#'   (\code{"density"} and \code{"pit"} only)
#' @return no return value, called for side effects (generating a plot)
#' @export
#' @method plot demixr_fit
#' @importFrom graphics curve legend
#' @examples
#' set.seed(1)
#' x <- c(rnorm(150, 0, 1), rnorm(50, 4, 1))
#' fit <- fit_norm2(x, n_runs = 1, NP = 20, itermax = 200, quiet = 0)
#' plot(fit)
#' plot(fit, which = "pit")
#' plot(fit, which = "qq")
plot.demixr_fit <- function(x, hist_bins = 60, col_hist = "gray85",
                            col_total = "black", col_comp1 = "steelblue",
                            col_comp2 = "firebrick",
                            which = c("density", "pit", "qq"), ...) {
  which <- match.arg(which)
  d <- x$data; p <- x$par
  if (which == "pit") {
    u <- .mix_cdf(d, p, x$family)
    hist(u, breaks = seq(0, 1, length.out = 11), col = col_hist, freq = FALSE,
         main = sprintf("PIT histogram (%s mixture)", x$family),
         xlab = "Probability integral transform", ...)
    abline(h = 1, col = col_total, lty = 2, lwd = 2)
    return(invisible(NULL))
  }
  if (which == "qq") {
    n <- length(d)
    th <- .mix_quantile(ppoints(n), p, x$family)
    plot(th, sort(d), col = "gray60",
         main = sprintf("Q-Q plot against the fitted %s mixture", x$family),
         xlab = "Fitted mixture quantiles", ylab = "Sample quantiles")
    abline(0, 1, col = col_total, lwd = 2)
    return(invisible(NULL))
  }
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
  cat(sprintf("Bootstrap for a two-component %s mixture (B = %d, %d converged)\n",
              x$family, x$B, x$n_success))
  cat(sprintf("Resampling: %s; refit: %s; %g%% percentile intervals\n\n",
              if (isTRUE(x$parametric)) "parametric" else "nonparametric",
              x$refit %||% "local", 100 * (x$ci_level %||% 0.95)))
  tab <- rbind(x$central, x$ci)
  rownames(tab)[1] <- if (identical(x$center, "mean")) "mean" else "median"
  print(round(tab, digits))
  if (identical(x$refit %||% "local", "local"))
    cat("\nNote: replicates were refitted locally from the original estimate; the global\n",
        "search was not repeated (see ?bootstrap_mix2, argument 'refit').\n", sep = "")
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
  crit <- x$criterion %||% "BIC"
  cat("DEmixR model selection\n\n")
  print(round(if (identical(crit, "AIC")) x$AICs else x$BICs, digits))
  cat(sprintf("\nPreferred family (lowest %s): %s\n", crit, x$best_family))
  if (!"lognormal" %in% names(x$all))
    cat("(lognormal family not considered: x contains non-positive values)\n")
  invisible(x)
}

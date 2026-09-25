# ---------- power-user init evaluation ----------
# CHANGED in 0.3.0: uses mix2_bounds()/input validation; supports
# exact log-likelihood; `success` still means L-BFGS-B convergence code 0; the
# returned parameters are now ordered (m1 <= m2), like those of the fit
# functions.

#' Evaluate initial parameter values for mixture fitting
#'
#' Runs a single L-BFGS-B optimization from the supplied starting values
#' inside the same bounds used by the fitting functions.
#'
#' @param par_init numeric vector of initial parameters (p, m1, s1, m2, s2)
#' @param x numeric vector of data
#' @param family "lognormal" or "normal"
#' @param lower numeric vector of lower bounds
#' @param upper numeric vector of upper bounds
#' @param pgtol numeric, gradient tolerance for optim
#' @param scale_ratio relative scale constraint, see \code{\link{fit_norm2}}
#'   (default 0 = none)
#' @return list with success flag (\code{TRUE} when L-BFGS-B reports
#'   convergence code 0), the optimized parameters (ordered so that
#'   \code{m1 <= m2}), log-likelihood, and convergence code and message
#' @export
#' @examples
#' set.seed(1)
#' x <- c(rnorm(150, 0, 1), rnorm(50, 4, 1))
#' ev <- evaluate_init(par_init = c(0.7, 0, 1, 4, 1), x = x, family = "normal")
#' ev$success
evaluate_init <- function(par_init, x, family = c("lognormal", "normal"),
                          lower = NULL, upper = NULL, pgtol = 1e-8,
                          scale_ratio = 0) {
  family <- match.arg(family)
  .check_data(x, family, warn_small = FALSE)
  if (!is.numeric(par_init) || length(par_init) != 5L)
    stop("par_init must be a numeric vector of length 5: (p, m1, s1, m2, s2)",
         call. = FALSE)
  bb <- .bounds_raw(x, family)
  lower <- lower %||% bb$lower
  upper <- upper %||% bb$upper
  .check_bounds(lower, upper)
  loglik_fn <- function(par, x) .mix_loglik(par, x, family)
  obj_fn <- .make_objective(family, scale_ratio)
  r <- .local_refine(par_init, obj_fn, x, lower, upper, pgtol)
  if (is.null(r$par)) return(list(success = FALSE, message = r$message))
  list(success = r$ok, par = order_components(r$par),
       logLik = loglik_fn(r$par, x),
       convergence = r$convergence, message = r$message)
}

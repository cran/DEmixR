# ---------- model selection ----------
# CHANGED in 0.3.0:
#   * defaults now match the fitting functions (n_runs = 10, NP = 100; 0.2.0
#     used n_runs = 1, NP = 50 for the selection step only);
#   * NEW `criterion` argument ("BIC", default, or "AIC") and `...` passed to
#     the fitting functions (e.g. lower/upper, scale_ratio);
#   * input is validated up front, and errors of the two fits are reported
#     instead of being silently swallowed;
#   * the result additionally stores `AICs` and `criterion`.

#' Select best mixture model (lognormal or normal) based on AIC or BIC
#'
#' Fits a two-component normal mixture and, if all observations are positive,
#' a two-component lognormal mixture, and returns the family with the lower
#' information criterion. Both densities are defined on the original scale of
#' \eqn{x}, so their likelihoods and information criteria are comparable.
#' When \code{x} contains non-positive values the lognormal family is not
#' possible and the choice is dictated by the support of the data, not by
#' the criterion.
#'
#' @param x numeric vector
#' @param n_runs number of DEoptim runs (default 10, as in
#'   \code{\link{fit_norm2}})
#' @param NP population size for DEoptim (default 100, as in
#'   \code{\link{fit_norm2}})
#' @param itermax maximum iterations
#' @param quiet verbosity
#' @param criterion \code{"BIC"} (default) or \code{"AIC"}
#' @param ... further arguments passed to \code{\link{fit_norm2}} and
#'   \code{\link{fit_lognorm2}}, e.g. \code{scale_ratio}
#' @return an object of class \code{demixr_select}: a list with the
#'   best-fitting model (\code{best}), all fitted models (\code{all}), the
#'   BIC of each (\code{BICs}), the AIC of each (\code{AICs}), the
#'   \code{criterion} used and \code{best_family}. Has a \code{print} method.
#' @export
#' @examples
#' \donttest{
#' set.seed(1)
#' x <- c(rnorm(150, 0, 1), rnorm(50, 4, 1))
#' mix <- select_best_mixture(x, n_runs = 1, NP = 20, itermax = 200, quiet = 0)
#' mix
#' mix$best$family
#' }
select_best_mixture <- function(x, n_runs = 10, NP = 100, itermax = 10000, quiet = 2,
                                criterion = c("BIC", "AIC"), ...) {
  criterion <- match.arg(criterion)
  .check_data(x, "normal", warn_small = FALSE)   # finite numeric, n, variance
  res_list <- list(); errs <- character()
  try_lognorm <- all(x > 0)
  if (try_lognorm) {
    res_ln <- tryCatch(fit_lognorm2(x, n_runs = n_runs, NP = NP, itermax = itermax,
                                    quiet = quiet, ...),
                       error = function(e) e)
    if (inherits(res_ln, "error")) errs <- c(errs, paste("lognormal:", conditionMessage(res_ln)))
    else res_list$lognormal <- res_ln
  }
  res_n <- tryCatch(fit_norm2(x, n_runs = n_runs, NP = NP, itermax = itermax,
                              quiet = quiet, ...),
                    error = function(e) e)
  if (inherits(res_n, "error")) errs <- c(errs, paste("normal:", conditionMessage(res_n)))
  else res_list$normal <- res_n
  if (length(res_list) == 0)
    stop("Both models failed: ", paste(errs, collapse = "; "), call. = FALSE)
  if (length(errs) > 0)
    warning("One family could not be fitted (", paste(errs, collapse = "; "), ")",
            call. = FALSE)
  BICs <- sapply(res_list, function(z) z$BIC)
  AICs <- sapply(res_list, function(z) z$AIC)
  crit <- if (criterion == "BIC") BICs else AICs
  best_family <- names(which.min(crit))
  out <- list(best = res_list[[best_family]], all = res_list, BICs = BICs, AICs = AICs,
              criterion = criterion, best_family = best_family)
  class(out) <- "demixr_select"
  out
}

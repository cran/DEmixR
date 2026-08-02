# ---------- model selection ----------
#' Select best mixture model (lognormal or normal) based on BIC
#'
#' @param x numeric vector
#' @param n_runs number of DEoptim runs
#' @param NP population size for DEoptim
#' @param itermax maximum iterations
#' @param quiet verbosity
#' @return an object of class \code{demixr_select}: a list with the
#'   best-fitting model (\code{best}), all fitted models (\code{all}), and
#'   the BIC of each (\code{BICs}). Has a \code{print} method.
#' @export
#' @examples
#' \donttest{
#' set.seed(1)
#' x <- c(rnorm(150, 0, 1), rnorm(50, 4, 1))
#' mix <- select_best_mixture(x, n_runs = 1, NP = 20, itermax = 200, quiet = 0)
#' mix
#' mix$best$family
#' }
select_best_mixture <- function(x, n_runs = 1, NP = 50, itermax = 10000, quiet = 2) {
  res_list <- list()
  try_lognorm <- all(x > 0)
  if (try_lognorm) {
    res_ln <- try(fit_lognorm2(x, n_runs = n_runs, NP = NP, itermax = itermax, quiet = quiet), silent = TRUE)
    if (!inherits(res_ln, "try-error")) res_list$lognormal <- res_ln
  }
  res_n <- try(fit_norm2(x, n_runs = n_runs, NP = NP, itermax = itermax, quiet = quiet), silent = TRUE)
  if (!inherits(res_n, "try-error")) res_list$normal <- res_n
  if (length(res_list) == 0) stop("Both models failed")
  BICs <- sapply(res_list, function(z) z$BIC)
  best_family <- names(which.min(BICs))
  out <- list(best = res_list[[best_family]], all = res_list, BICs = BICs,
              best_family = best_family)
  class(out) <- "demixr_select"
  out
}

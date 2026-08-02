#' Fit 2-component lognormal mixture
#'
#' @param x numeric vector of data to fit
#' @param ... additional arguments passed to \code{\link{.fit_mix2_core}}
#' @return an object of class \code{demixr_fit}: a list with the fitted
#'   parameters (\code{par}), \code{logLik}, \code{AIC}, \code{BIC}, and
#'   convergence information. Has \code{print}, \code{summary}, and
#'   \code{plot} methods.
#' @export
#' @importFrom DEoptim DEoptim
#' @importFrom DEoptim DEoptim.control
#' @importFrom pbapply pbsapply
#' @examples
#' set.seed(1)
#' x <- c(rlnorm(150, 0, 0.5), rlnorm(50, 2, 0.3))
#' fit <- fit_lognorm2(x, n_runs = 1, NP = 20, itermax = 200, quiet = 0)
#' fit
#' \donttest{
#' plot(fit)
#' }
fit_lognorm2 <- function(x, ...) .fit_mix2_core(x, family = "lognormal", ...)

#' Fit 2-component normal mixture
#'
#' @param x numeric vector of data to fit
#' @param ... additional arguments passed to \code{\link{.fit_mix2_core}}
#' @return an object of class \code{demixr_fit}: a list with the fitted
#'   parameters (\code{par}), \code{logLik}, \code{AIC}, \code{BIC}, and
#'   convergence information. Has \code{print}, \code{summary}, and
#'   \code{plot} methods.
#' @export
#' @importFrom DEoptim DEoptim
#' @importFrom DEoptim DEoptim.control
#' @importFrom pbapply pbsapply
#' @examples
#' set.seed(1)
#' x <- c(rnorm(150, 0, 1), rnorm(50, 4, 1))
#' fit <- fit_norm2(x, n_runs = 1, NP = 20, itermax = 200, quiet = 0)
#' fit
#' \donttest{
#' plot(fit)
#' }
fit_norm2 <- function(x, ...) .fit_mix2_core(x, family = "normal", ...)

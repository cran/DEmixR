#' Fit 2-component lognormal mixture
#'
#' Finds the best two-component lognormal mixture inside the bounded parameter
#' region returned by \code{\link{mix2_bounds}}, by differential evolution
#' followed by an L-BFGS-B refinement. The result is the best solution found
#' within those bounds, \emph{not} a global maximum of the unrestricted
#' likelihood (which is unbounded). The parameters \code{m1, s1, m2, s2} are
#' the \code{meanlog} and \code{sdlog} of each component; components are
#' ordered so that \code{m1 <= m2}.
#'
#' @param x numeric vector of data to fit (positive, finite, at least 10
#'   observations)
#' @param ... additional arguments passed to \code{\link{.fit_mix2_core}}
#'   (for example \code{n_runs}, \code{NP}, \code{lower},
#'   \code{upper}, \code{scale_ratio})
#' @return an object of class \code{demixr_fit}: a list with the fitted
#'   parameters (\code{par}), \code{logLik}, \code{AIC}, \code{BIC},
#'   convergence information (\code{convergence}, \code{source},
#'   \code{local_convergence}), the bounds used, the log-likelihood reached by
#'   each DE run (\code{de_logLik}) and \code{diagnostics}. Has \code{print},
#'   \code{summary}, and \code{plot} methods.
#' @seealso \code{\link{mix2_bounds}}, \code{\link{bootstrap_mix2}}
#' @export
#' @importFrom DEoptim DEoptim
#' @importFrom DEoptim DEoptim.control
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
#' Finds the best two-component normal mixture inside the bounded parameter
#' region returned by \code{\link{mix2_bounds}}, by differential evolution
#' followed by an L-BFGS-B refinement. The result is the best solution found
#' within those bounds, \emph{not} a global maximum of the unrestricted
#' likelihood (which is unbounded for component-specific variances).
#' Components are ordered so that \code{m1 <= m2}.
#'
#' @param x numeric vector of data to fit (finite, at least 10 observations)
#' @param ... additional arguments passed to \code{\link{.fit_mix2_core}}
#'   (for example \code{n_runs}, \code{NP}, \code{lower},
#'   \code{upper}, \code{scale_ratio})
#' @return an object of class \code{demixr_fit}: a list with the fitted
#'   parameters (\code{par}), \code{logLik}, \code{AIC}, \code{BIC},
#'   convergence information (\code{convergence}, \code{source},
#'   \code{local_convergence}), the bounds used, the log-likelihood reached by
#'   each DE run (\code{de_logLik}) and \code{diagnostics}. Has \code{print},
#'   \code{summary}, and \code{plot} methods.
#' @seealso \code{\link{mix2_bounds}}, \code{\link{bootstrap_mix2}}
#' @export
#' @importFrom DEoptim DEoptim
#' @importFrom DEoptim DEoptim.control
#' @examples
#' set.seed(1)
#' x <- c(rnorm(150, 0, 1), rnorm(50, 4, 1))
#' fit <- fit_norm2(x, n_runs = 1, NP = 20, itermax = 200, quiet = 0)
#' fit
#' \donttest{
#' plot(fit)
#' }
fit_norm2 <- function(x, ...) .fit_mix2_core(x, family = "normal", ...)

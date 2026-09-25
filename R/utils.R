#' @keywords internal
#' @noRd
NULL

`%||%` <- function(a, b) if (!is.null(a)) a else b

.par_names <- c("p", "m1", "s1", "m2", "s2")

# ---------------------------------------------------------------------------
# CHANGED in 0.3.0 (whole file reorganized):
#   * default_bounds_norm2()/default_bounds_lognorm2() are replaced by the
#     exported, documented mix2_bounds() (same default numbers as 0.2.0, but
#     the scale factors and mixing-proportion range are now arguments).
#   * NEW .check_data(), .check_ranges(), .check_bounds(): input validation.
#   * NEW .diagnose_fit(): boundary / tiny-component diagnostics.
#   * NEW .mix_cdf(), .mix_quantile(): used by the new PIT / Q-Q plots.
#   * order_components() is unchanged.
# ---------------------------------------------------------------------------

#' Parameter bounds used by the DEmixR fitting functions
#'
#' DEmixR does not maximize the likelihood over the whole natural parameter
#' space. The likelihood of a heteroscedastic normal (or lognormal) mixture is
#' unbounded -- a component can collapse onto a single observation -- so the
#' differential-evolution search and the local refinement are carried out
#' inside a box whose limits are derived from the data. \code{mix2_bounds()}
#' returns that box so that it can be inspected, modified and passed back to
#' \code{\link{fit_norm2}} / \code{\link{fit_lognorm2}} through \code{lower} and
#' \code{upper}.
#'
#' For a normal mixture, with \eqn{s_x} the sample standard deviation of
#' \eqn{x}, the default limits are
#' \itemize{
#'   \item mixing proportion \eqn{p}: \code{p_range} (default 0.001 to 0.999);
#'   \item component means \eqn{m_1, m_2}: \eqn{[\min(x) - 2 s_x, \max(x)]} and
#'     \eqn{[\min(x), \max(x) + 2 s_x]}, respectively. The two means are
#'     \emph{not} restricted to opposite sides of the median; component labels
#'     are assigned after estimation by ordering the means;
#'   \item component standard deviations: \eqn{s_x} times \code{scale_range}
#'     (default 0.1 to 10).
#' }
#' For a lognormal mixture the same construction is applied on the log scale
#' (\eqn{y = \log x}, \eqn{s_y = }\code{sd(y)}), with the mean limits
#' padded by 2 log units instead of \eqn{2 s_x}. The parameters \eqn{m_j} and
#' \eqn{s_j} of the lognormal model are the \code{meanlog} and \code{sdlog}
#' of component \eqn{j}.
#'
#' Because of these limits the fitted values are the best solution found
#' \emph{within the box}, not a global maximum of the unrestricted likelihood.
#' The factors 0.1 and 10 are pragmatic regularization choices; a solution
#' that lies on a bound (reported by the fitting functions) indicates that the
#' bounds, not the data, determined that estimate.
#'
#' A relative constraint on the ratio of the component scales (Hathaway, 1985)
#' is available separately through the \code{scale_ratio} argument of the
#' fitting functions.
#'
#' @references Hathaway, R. J. (1985). A constrained formulation of
#'   maximum-likelihood estimation for normal mixture distributions.
#'   \emph{The Annals of Statistics}, 13(2), 795-800.
#' @param x numeric vector of data (strictly positive for
#'   \code{family = "lognormal"}).
#' @param family \code{"normal"} or \code{"lognormal"}.
#' @param scale_range numeric length 2; lower and upper limits of the
#'   component standard deviations, expressed as multiples of the sample
#'   standard deviation on the model's working scale (the original scale for
#'   the normal family and the log scale for the lognormal family).
#' @param p_range numeric length 2; lower and upper limit of the mixing
#'   proportion \code{p}.
#' @return A list with numeric vectors \code{lower} and \code{upper} (named
#'   \code{p, m1, s1, m2, s2}).
#' @export
#' @examples
#' set.seed(1)
#' x <- c(rnorm(150, 0, 1), rnorm(50, 4, 1))
#' mix2_bounds(x, "normal")
#' # tighter scale bounds
#' mix2_bounds(x, "normal", scale_range = c(0.2, 5))
mix2_bounds <- function(x, family = c("normal", "lognormal"),
                        scale_range = c(0.1, 10), p_range = c(0.001, 0.999)) {
  family <- match.arg(family)
  .check_data(x, family, warn_small = FALSE)
  .check_ranges(scale_range, p_range)
  .bounds_raw(x, family, scale_range, p_range)
}

# Unchecked construction of the bounds (used inside bootstrap replicates).
# The numbers are identical to those of default_bounds_norm2() and
# default_bounds_lognorm2() in 0.2.0 when scale_range = c(0.1, 10) and
# p_range = c(0.001, 0.999).
.bounds_raw <- function(x, family, scale_range = c(0.1, 10),
                        p_range = c(0.001, 0.999)) {
  if (family == "lognormal") {
    y <- log(x); sdy <- sd(y)
    lb <- c(p_range[1], min(y) - 2, sdy * scale_range[1], min(y), sdy * scale_range[1])
    ub <- c(p_range[2], max(y), sdy * scale_range[2], max(y) + 2, sdy * scale_range[2])
  } else {
    sx <- sd(x)
    lb <- c(p_range[1], min(x) - 2 * sx, sx * scale_range[1], min(x), sx * scale_range[1])
    ub <- c(p_range[2], max(x), sx * scale_range[2], max(x) + 2 * sx, sx * scale_range[2])
  }
  names(lb) <- names(ub) <- .par_names
  list(lower = lb, upper = ub)
}

#' Reorder mixture components to prevent label switching
#' @noRd
order_components <- function(par) {
  p <- par[1]; mu1 <- par[2]; s1 <- par[3]; mu2 <- par[4]; s2 <- par[5]
  if (mu1 <= mu2) c(p, mu1, s1, mu2, s2) else c(1 - p, mu2, s2, mu1, s1)
}

# ---------------------------------------------------------------- validation
.check_data <- function(x, family = "normal", min_n = 10L, warn_small = TRUE) {
  if (!is.numeric(x) || any(!is.finite(x)))
    stop("x must be a numeric vector without NA, NaN or infinite values", call. = FALSE)
  if (family == "lognormal" && any(x <= 0))
    stop("x must be >0 for lognormal", call. = FALSE)
  if (length(x) < min_n)
    stop(sprintf("x must contain at least %d observations (n = %d)", min_n, length(x)),
         call. = FALSE)
  y <- if (family == "lognormal") log(x) else x
  if (length(unique(y)) < 3L || sd(y) <= sqrt(.Machine$double.eps) * max(1, abs(mean(y))))
    stop("x has (numerically) zero variance or fewer than 3 distinct values; ",
         "a two-component mixture cannot be fitted", call. = FALSE)
  if (warn_small && length(x) < 50L)
    warning(sprintf(paste0("n = %d is small for a five-parameter mixture; ",
                           "estimates may be unstable and a component may capture ",
                           "only a handful of observations"), length(x)),
            call. = FALSE)
  invisible(TRUE)
}

.check_ranges <- function(scale_range, p_range) {
  if (!is.numeric(scale_range) || length(scale_range) != 2L || anyNA(scale_range) ||
      scale_range[1] <= 0 || scale_range[1] >= scale_range[2])
    stop("scale_range must be two increasing positive numbers", call. = FALSE)
  if (!is.numeric(p_range) || length(p_range) != 2L || anyNA(p_range) ||
      p_range[1] <= 0 || p_range[2] >= 1 || p_range[1] >= p_range[2])
    stop("p_range must be two increasing numbers in (0, 1)", call. = FALSE)
  invisible(TRUE)
}

.check_bounds <- function(lower, upper) {
  ok <- is.numeric(lower) && is.numeric(upper) && length(lower) == 5L &&
    length(upper) == 5L && all(is.finite(lower)) && all(is.finite(upper))
  if (!ok) stop("lower and upper must be finite numeric vectors of length 5 ",
                "for (p, m1, s1, m2, s2)", call. = FALSE)
  if (any(lower >= upper)) stop("each element of lower must be smaller than the ",
                                "corresponding element of upper", call. = FALSE)
  if (lower[1] <= 0 || upper[1] >= 1)
    stop("the bounds of p must lie inside (0, 1)", call. = FALSE)
  if (lower[3] <= 0 || lower[5] <= 0)
    stop("the lower bounds of the standard deviations must be positive", call. = FALSE)
  invisible(TRUE)
}

# ------------------------------------------------------------ mixture helpers
.ldens <- function(x, m, s, family) {
  if (family == "lognormal") dlnorm(x, m, s, log = TRUE) else dnorm(x, m, s, log = TRUE)
}

# posterior probability of component 1 for every observation
.resp1 <- function(par, x, family) {
  a <- log(par[1]) + .ldens(x, par[2], par[3], family)
  b <- log1p(-par[1]) + .ldens(x, par[4], par[5], family)
  plogis(a - b)
}

.mix_cdf <- function(q, par, family) {
  cdf <- if (family == "lognormal") plnorm else pnorm
  par[1] * cdf(q, par[2], par[3]) + (1 - par[1]) * cdf(q, par[4], par[5])
}

# quantile function of the fitted mixture by interpolation of its CDF on a
# fine grid (on the log scale for the lognormal family)
.mix_quantile <- function(u, par, family, ngrid = 20000L) {
  lo <- min(par[c(2, 4)] - 8 * par[c(3, 5)]); hi <- max(par[c(2, 4)] + 8 * par[c(3, 5)])
  g <- seq(lo, hi, length.out = ngrid)
  Fg <- if (family == "lognormal") .mix_cdf(exp(g), par, family) else .mix_cdf(g, par, family)
  keep <- !duplicated(Fg)
  q <- stats::approx(Fg[keep], g[keep], xout = u, rule = 2, ties = "ordered")$y
  if (family == "lognormal") exp(q) else q
}

# Diagnostics of a fitted solution: boundary solutions and components that
# capture (almost) no observations. Bounds for the scales and means are
# compared with the union of the component-specific limits so that the check
# does not depend on which component label the solution received.
.diagnose_fit <- function(par, x, family, lower, upper, min_comp_n = 5) {
  tol <- 1e-4
  msgs <- character()
  s_lo <- min(lower[c(3, 5)]); s_hi <- max(upper[c(3, 5)])
  m_lo <- min(lower[c(2, 4)]); m_hi <- max(upper[c(2, 4)])
  for (j in 1:2) {
    s <- par[c(3, 5)[j]]
    if (s - s_lo <= tol * (s_hi - s_lo))
      msgs <- c(msgs, sprintf("the scale of component %d is on its lower bound", j))
    if (s_hi - s <= tol * (s_hi - s_lo))
      msgs <- c(msgs, sprintf("the scale of component %d is on its upper bound", j))
    m <- par[c(2, 4)[j]]
    if (m - m_lo <= tol * (m_hi - m_lo) || m_hi - m <= tol * (m_hi - m_lo))
      msgs <- c(msgs, sprintf("the location of component %d is on a bound", j))
  }
  p_lo <- min(lower[1], 1 - upper[1])
  if (min(par[1], 1 - par[1]) - p_lo <= tol * (upper[1] - lower[1]))
    msgs <- c(msgs, "a mixing proportion is on its bound")
  # expected number of observations per component (sum of posterior
  # probabilities). Hard assignment (probability > 0.5) is deliberately not
  # used: a legitimate narrow component nested inside a wide one is the most
  # probable source of almost no observation.
  n1 <- sum(.resp1(par, x, family))
  comp_n <- c(comp1 = n1, comp2 = length(x) - n1)
  if (any(comp_n < min_comp_n))
    msgs <- c(msgs, sprintf(paste0("component %s has an expected size of fewer than %d ",
                                   "observations (sum of posterior probabilities)"),
                            paste(which(comp_n < min_comp_n), collapse = " and "), min_comp_n))
  list(comp_n = comp_n, suspect = length(msgs) > 0L, messages = msgs)
}

# ---------------------------------------------------------------------------
# CHANGED in 0.3.0:
#   * The log-likelihood is now evaluated exactly with a log-sum-exp
#     calculation. 0.2.0 computed sum(log(d + 1e-12)), which silently capped the
#     contribution of every observation whose mixture density was below 1e-12.
#   * loglik_norm()/loglik_lognorm() are kept as thin wrappers.
# ---------------------------------------------------------------------------

#' Log-likelihood of a two-component mixture
#'
#' @param params numeric vector (p, m1, s1, m2, s2)
#' @param x data
#' @param family "normal" or "lognormal"
#' @return a finite number; -1e12 for parameter values outside the model
#'   (p not in (0, 1) or non-positive scale)
#' @noRd
.mix_loglik <- function(params, x, family) {
  p <- params[1]; m1 <- params[2]; s1 <- params[3]; m2 <- params[4]; s2 <- params[5]
  if (!is.finite(p) || !is.finite(s1) || !is.finite(s2) ||
      p <= 0 || p >= 1 || s1 <= 0 || s2 <= 0) return(-1e12)
  a <- log(p) + .ldens(x, m1, s1, family)
  b <- log1p(-p) + .ldens(x, m2, s2, family)
  m <- pmax(a, b)
  res <- sum(m + log(exp(a - m) + exp(b - m)))
  if (is.finite(res)) res else -1e12
}

loglik_lognorm <- function(params, x)
  .mix_loglik(params, x, "lognormal")

loglik_norm <- function(params, x)
  .mix_loglik(params, x, "normal")

# CHANGED in 0.3.0: optional Hathaway-type relative scale constraint min(s1, s2) / max(s1, s2) >= r, enforced
# by a quadratic penalty so that both DE and L-BFGS-B can handle it.
.ratio_penalty <- function(par, r, n) {
  if (r <= 0) return(0)
  ratio <- min(par[3], par[5]) / max(par[3], par[5])
  1e4 * n * max(0, r - ratio)^2
}

# objective (log-likelihood minus penalty) as a function(par, x)
.make_objective <- function(family, scale_ratio = 0) {
  if (scale_ratio > 0)
    function(par, x) .mix_loglik(par, x, family) -
      .ratio_penalty(par, scale_ratio, length(x))
  else
    function(par, x) .mix_loglik(par, x, family)
}

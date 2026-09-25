# ---------- core fit ----------
# ---------------------------------------------------------------------------
# CHANGED in 0.3.0 (.fit_mix2_core() rewritten; demulti.R is unchanged):
#   * input validation (finite values, minimum n, non-zero variance, bounds);
#   * exact log-likelihood evaluated with a stable log-sum-exp calculation;
#   * bounds are constructed by mix2_bounds() and controlled by scale_range /
#     p_range; user-supplied bounds are validated;
#   * L-BFGS-B convergence codes are checked: a refinement that did not
#     converge (code != 0) is no longer accepted -- the DE solution is
#     returned instead, with a warning;
#   * `convergence` and `message` now describe the candidate that was actually
#     returned (0.2.0 always reported the DE-local run);
#   * NEW arguments: scale_range, p_range, scale_ratio, min_comp_n;
#   * parallelType = 1 now gives a clear error when 'parallelly' (needed by
#     DEoptim) is missing; 'parallelly' is listed under Suggests;
#   * parallelType = 1 uses a self-contained PSOCK-safe objective so that
#     internal DEmixR functions are available on workers; the API and numerical
#     objective are unchanged;
#   * default n_runs lowered from 20 to 10;
#   * the fit object additionally stores source, local_convergence, bounds,
#     settings, de_logLik and diagnostics; a warning is issued for solutions
#     on a bound or components whose expected size is < min_comp_n observations.
# ---------------------------------------------------------------------------

# Local L-BFGS-B refinement with an explicit success flag. Success requires
# optim() to return convergence code 0 and a finite objective.
.local_refine <- function(start, loglik_fn, x, lower, upper, pgtol = 1e-8,
                          maxit = 100000L, factr = 1e7) {
  start <- pmin(pmax(start, lower), upper)
  res <- tryCatch(
    optim(start, fn = function(par) -loglik_fn(par, x), method = "L-BFGS-B",
          lower = lower, upper = upper,
          control = list(factr = factr, pgtol = pgtol, maxit = maxit)),
    error = function(e) e)
  if (inherits(res, "error"))
    return(list(ok = FALSE, par = NULL, logLik = NA_real_,
                convergence = NA_integer_, message = conditionMessage(res)))
  list(ok = (res$convergence == 0L) && is.finite(res$value) && res$value < 1e11,
       par = res$par, logLik = -res$value, convergence = res$convergence,
       message = if (is.null(res$message)) "" else res$message)
}

#' Core two-component mixture fitter (differential evolution + local refinement)
#'
#' Workhorse behind \code{\link{fit_norm2}} and \code{\link{fit_lognorm2}}. Runs
#' one or more differential-evolution searches via \pkg{DEoptim} inside the
#' bounds returned by \code{\link{mix2_bounds}} and then refines the best
#' candidate with a local \code{"L-BFGS-B"} \code{\link[stats]{optim}} step.
#' Not exported; the tuning arguments documented here are the ones users
#' pass through the \code{...} of the exported fit functions.
#'
#' @param x numeric data vector (strictly positive when
#'   \code{family = "lognormal"}); at least 10 finite observations with
#'   non-zero variance.
#' @param family character; either \code{"lognormal"} or \code{"normal"}.
#' @param lower,upper optional numeric vectors of length 5 giving box
#'   constraints for the parameters \code{(p, mu1, s1, mu2, s2)}. When
#'   \code{NULL} they are derived from the data by \code{\link{mix2_bounds}}.
#' @param NP DEoptim population size.
#' @param itermax maximum number of DEoptim iterations per run.
#' @param reltol,steptol DEoptim convergence controls (relative tolerance and
#'   the number of stall iterations allowed before stopping).
#' @param F,CR,strategy DEoptim differential-weighting, crossover-probability,
#'   and strategy controls (see \code{\link[DEoptim]{DEoptim.control}}).
#' @param parallelType passed to \code{\link[DEoptim]{DEoptim.control}}:
#'   \code{0} = serial (default); \code{1} = the \pkg{parallel} package (this
#'   needs the \pkg{parallelly} package, which DEoptim only suggests; DEmixR
#'   therefore lists it under \code{Suggests}); \code{2} = \pkg{foreach}
#'   (needs a registered foreach backend). See the DEoptim documentation for
#'   your installed version.
#' @param packages,parVar passed to \code{\link[DEoptim]{DEoptim.control}} to
#'   set up parallel workers when \code{parallelType != 0}.
#' @param n_runs number of independent DEoptim runs (default 10); the run with
#'   the best objective is refined locally.
#' @param quiet verbosity: \code{0} = silent, \code{1} = per-run messages and
#'   DEoptim trace, \code{2} = a text progress bar.
#' @param par_init optional numeric vector of length 5 giving user starting
#'   values for an additional local optimization, compared against the
#'   DE-based solution.
#' @param pgtol projected-gradient tolerance for the \code{"L-BFGS-B"}
#'   refinement.
#' @param scale_range,p_range multiplicative limits of the component standard
#'   deviations and range of the mixing proportion used to build the default
#'   bounds; see \code{\link{mix2_bounds}}. Ignored when \code{lower}/\code{upper}
#'   are supplied.
#' @param scale_ratio optional Hathaway-type relative constraint on the two
#'   component standard deviations, \code{min(s1, s2) / max(s1, s2) >= scale_ratio}
#'   (default 0 = no constraint; must be in [0, 1)). Hathaway (1985) showed that
#'   a constraint on the ratio of the component scales removes the singularities
#'   of the heteroscedastic likelihood. It is enforced approximately by a
#'   quadratic penalty (weight \code{1e4 * n}); the reported
#'   log-likelihood is the exact one at the returned parameters. Larger values
#'   exclude spurious narrow components but also exclude true solutions whose
#'   scale ratio is smaller than \code{scale_ratio}, so choose it with the
#'   subject matter in mind. It is applied in addition to \code{scale_range}.
#' @param min_comp_n a warning is issued when the expected size of a component
#'   (the sum of its posterior probabilities over all observations, about
#'   \code{n * p} at the optimum) is smaller than this number (default 5).
#'   Solutions on a bound of the parameter box are reported as well.
#' @return An object of class \code{demixr_fit} (see \code{\link{fit_norm2}}).
#' @keywords internal
.fit_mix2_core <- function(x, family = c("lognormal", "normal"),
                           lower = NULL, upper = NULL,
                           NP = 100, itermax = 10000, reltol = 5e-6, steptol = 50,
                           F = 0.8, CR = 0.9, strategy = 2, parallelType = 0,
                           packages = c("stats"), parVar = NULL,
                           n_runs = 10, quiet = 2,
                           par_init = NULL, pgtol = 1e-8,
                           scale_range = c(0.1, 10),
                           p_range = c(0.001, 0.999), scale_ratio = 0,
                           min_comp_n = 5) {
  family <- match.arg(family)
  .check_data(x, family)
  .check_ranges(scale_range, p_range)
  if (!is.numeric(scale_ratio) || length(scale_ratio) != 1L || is.na(scale_ratio) ||
      scale_ratio < 0 || scale_ratio >= 1)
    stop("scale_ratio must be a single number in [0, 1)", call. = FALSE)
  if (!is.numeric(n_runs) || length(n_runs) != 1L || n_runs < 1)
    stop("n_runs must be a positive integer", call. = FALSE)
  if (!is.null(par_init) && (!is.numeric(par_init) || length(par_init) != 5L))
    stop("par_init must be a numeric vector of length 5: (p, m1, s1, m2, s2)",
         call. = FALSE)
  if (identical(as.numeric(parallelType), 1) && !requireNamespace("parallelly", quietly = TRUE))
    stop("parallelType = 1 requires the 'parallelly' package (used by DEoptim); ",
         "install it or use parallelType = 0", call. = FALSE)

  bounds_user <- !is.null(lower) || !is.null(upper)
  bb <- .bounds_raw(x, family, scale_range, p_range)
  lower <- lower %||% bb$lower
  upper <- upper %||% bb$upper
  .check_bounds(lower, upper)
  names(lower) <- names(upper) <- .par_names

  loglik_fn <- function(par, x) .mix_loglik(par, x, family)  # exact
  obj_fn <- .make_objective(family, scale_ratio)  # exact - penalty

  demulti <- .run_demulti(obj_fn, x, lower, upper,
                          NP, itermax, reltol, steptol, F, CR, strategy,
                          parallelType, packages, parVar,
                          n_runs, quiet, family, scale_ratio)
  de_bestpar <- demulti$best_fit
  de_ll <- obj_fn(de_bestpar, x)
  if (!is.finite(de_ll) || de_ll <= -1e11) stop("Optimization failed", call. = FALSE)

  # Candidate solutions. A local refinement is only accepted when L-BFGS-B
  # reports convergence code 0; otherwise the DE solution is used.
  candidates <- list()
  local_from_de <- .local_refine(de_bestpar, obj_fn, x, lower, upper, pgtol)
  if (local_from_de$ok) {
    candidates$DEoptim <- list(par = order_components(local_from_de$par),
                               logLik = local_from_de$logLik, source = "DEoptim",
                               convergence = 0L, message = local_from_de$message)
  } else {
    warning(sprintf(paste0("L-BFGS-B refinement of the DE solution did not converge ",
                           "(code %s: %s); returning the unrefined DE solution"),
                    local_from_de$convergence, local_from_de$message), call. = FALSE)
  }
  if (!is.null(par_init)) {
    local_from_init <- .local_refine(par_init, obj_fn, x, lower, upper, pgtol)
    if (local_from_init$ok) {
      candidates$par_init <- list(par = order_components(local_from_init$par),
                                  logLik = local_from_init$logLik, source = "par_init",
                                  convergence = 0L, message = local_from_init$message)
    } else {
      warning(sprintf(paste0("L-BFGS-B run from par_init did not converge ",
                             "(code %s: %s); par_init candidate ignored"),
                      local_from_init$convergence, local_from_init$message), call. = FALSE)
    }
  }
  candidates$DEoptim_nolocal <- list(par = order_components(de_bestpar), logLik = de_ll,
                                     source = "DEoptim_nolocal", convergence = NA_integer_,
                                     message = "DEoptim solution (no converged local refinement)")

  best <- candidates[[which.max(vapply(candidates, function(z) z$logLik, numeric(1)))]]
  best_par <- order_components(best$par)
  names(best_par) <- .par_names
  best_logLik <- loglik_fn(best_par, x)   # exact log-likelihood (no penalty)

  diag <- .diagnose_fit(best_par, x, family, lower, upper, min_comp_n)
  for (m in diag$messages) warning("DEmixR: ", m, call. = FALSE)

  k <- 5L; n <- length(x)
  out <- list(family = family, data = x, par = best_par, logLik = best_logLik,
              AIC = -2 * best_logLik + 2 * k,
              BIC = -2 * best_logLik + log(n) * k,
              convergence = best$convergence,
              message = best$message,
              source = best$source,
              local_convergence = local_from_de$convergence,
              lower = lower, upper = upper, bounds_user = bounds_user,
              scale_ratio = scale_ratio,
              scale_range = scale_range, p_range = p_range,
              de_logLik = -demulti$bestvals,
              settings = list(NP = NP, itermax = itermax, reltol = reltol,
                              steptol = steptol, F = F, CR = CR, strategy = strategy,
                              n_runs = n_runs, pgtol = pgtol),
              diagnostics = diag)
  class(out) <- "demixr_fit"
  out
}

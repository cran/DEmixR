# ---------- bootstrap ----------
# CHANGED in 0.3.0 (bootstrap_mix2() rewritten):
#   * NEW `refit` argument: "local" (as in 0.2.0: L-BFGS-B started at the
#     original estimate) or "de" (each replicate is refitted with a DE search
#     followed by L-BFGS-B, i.e. the same procedure as the original fit);
#   * default bounds are recomputed from every bootstrap sample (the same rule
#     as for the original fit) unless the fit used user-supplied bounds;
#   * replicates are accepted only if L-BFGS-B converged (code 0) -- 0.2.0
#     only dropped replicates that raised an R error; failures are counted
#     (n_failed) and a warning is given when many replicates fail;
#   * the exact log-likelihood of the fit is used;
#   * `center` argument; the default summary is now the median for BOTH
#     families (0.2.0: mean for normal, median for lognormal); the mean and
#     the median are always returned;
#   * the documentation of `parallelType` is corrected (see below).

#' Bootstrap mixture parameters
#'
#' Parametric or nonparametric bootstrap of the five parameters of a fitted
#' two-component mixture, with percentile confidence intervals.
#'
#' Two refitting strategies are available. With \code{refit = "local"} (the
#' default, fast) every replicate is refitted by a local L-BFGS-B
#' optimization started at the original estimate. This does \emph{not} repeat
#' the global search, so it does not propagate uncertainty arising from
#' multimodality of the likelihood: a replicate whose likelihood has a
#' different dominant mode may be pulled back to the original solution.
#' With \code{refit = "de"} every replicate is refitted with the same
#' procedure as the original fit (a differential-evolution search followed by
#' L-BFGS-B; the DE settings are controlled by \code{de_control}); this is
#' much slower. Percentile intervals of mixture parameters can behave poorly
#' with weakly separated components, small mixing proportions or solutions on
#' the bounds; their coverage should not be taken for granted.
#'
#' @param fit fitted object from fit_lognorm2 or fit_norm2
#' @param x numeric vector (if fit not provided)
#' @param par numeric vector of parameters (if fit not provided)
#' @param family "lognormal" or "normal" (if fit not provided)
#' @param B number of bootstrap replicates
#' @param parametric logical, parametric bootstrap if TRUE
#' @param boot_size size or fraction (if between 0 and 1) of bootstrap sample
#' @param parallelType values 0 or 1 run serially. An integer greater than 1 is
#'   passed to \code{\link[pbapply]{pblapply}} as the number of worker
#'   processes (forking, so Unix-alikes only: on Windows an integer value is
#'   ignored by \pkg{pbapply} and the bootstrap runs serially). It is
#'   \emph{not} the \pkg{DEoptim} \code{parallelType} used by the fitting
#'   functions.
#' @param quiet 0/1/2 for verbosity (0 suppresses the progress bar)
#' @param ci_level confidence level
#' @param refit \code{"local"} (default) or \code{"de"}; see Details
#' @param center summary reported in \code{central}: \code{"median"}
#'   (default) or \code{"mean"} of the bootstrap distribution
#' @param de_control list of DE settings used when \code{refit = "de"}; any of
#'   \code{NP} (default 50), \code{itermax} (2000), \code{n_runs} (1),
#'   \code{reltol}, \code{steptol}, \code{F}, \code{CR}, \code{strategy}
#' @section Reproducibility: No \code{seed} argument is provided. Call
#'   \code{\link[base]{set.seed}()} before the call for reproducible resampling
#'   (only guaranteed for \code{parallelType} 0 or 1, i.e. serial execution;
#'   forked workers do not generally reproduce from a single seed).
#' @param scale_ratio relative scale constraint, taken from \code{fit} unless
#'   given; see \code{\link{fit_norm2}}
#' @return an object of class \code{demixr_boot}: a list with the converged
#'   bootstrap estimates (\code{ests_clean}), the chosen summary
#'   (\code{central}), the \code{mean} and \code{median}, percentile
#'   confidence intervals (\code{ci}), the number of converged
#'   (\code{n_success}) and failed (\code{n_failed}) replicates and the
#'   \code{refit} strategy. Has a \code{print} method.
#' @export
#' @importFrom pbapply pblapply
#' @examples
#' \donttest{
#' set.seed(1)
#' x <- c(rnorm(150, 0, 1), rnorm(50, 4, 1))
#' fit <- fit_norm2(x, n_runs = 1, NP = 20, itermax = 200, quiet = 0)
#' boot <- bootstrap_mix2(fit, B = 20, quiet = 0)
#' boot
#' }
bootstrap_mix2 <- function(fit = NULL, x = NULL, par = NULL, family = NULL,
                           B = 1000, parametric = TRUE, boot_size = NULL,
                           parallelType = 0, quiet = 2, ci_level = 0.95,
                           refit = c("local", "de"), center = c("median", "mean"),
                           de_control = list(), scale_ratio = NULL) {
  if (!requireNamespace("pbapply", quietly = TRUE)) stop("Install 'pbapply' first")
  refit <- match.arg(refit); center <- match.arg(center)

  bounds_user <- FALSE; lower0 <- upper0 <- NULL
  scale_range <- c(0.1, 10); p_range <- c(0.001, 0.999)
  if (!is.null(fit)) {
    x <- fit$data; par <- fit$par; family <- fit$family
    scale_ratio <- scale_ratio %||% fit$scale_ratio
    bounds_user <- isTRUE(fit$bounds_user)
    if (bounds_user) { lower0 <- fit$lower; upper0 <- fit$upper }
    scale_range <- fit$scale_range %||% scale_range
    p_range <- fit$p_range %||% p_range
  }
  scale_ratio <- scale_ratio %||% 0
  if (is.null(x) || is.null(par) || is.null(family)) stop("Provide fit or (x, par, family)")
  if (!family %in% c("normal", "lognormal")) stop("family must be 'normal' or 'lognormal'")
  if (!is.numeric(par) || length(par) != 5L) stop("par must be a numeric vector of length 5")
  .check_data(x, family, warn_small = FALSE)
  n <- length(x); if (is.null(boot_size)) boot_size <- n
  if (boot_size > 0 && boot_size < 1) boot_size <- floor(boot_size * n)
  if (!is.numeric(B) || B < 2) stop("B must be at least 2")

  dc <- utils::modifyList(list(NP = 50, itermax = 2000, n_runs = 1, reltol = 5e-6,
                               steptol = 50, F = 0.8, CR = 0.9, strategy = 2), de_control)
  loglik_fn <- .make_objective(family, scale_ratio)

  FUN_boot <- function(b) {
    if (parametric) {
      z_b <- rbinom(boot_size, 1, par[1])
      xb <- numeric(boot_size)
      n1 <- sum(z_b == 1)
      if (family == "lognormal") {
        xb[z_b == 1] <- rlnorm(n1, par[2], par[3]); xb[z_b == 0] <- rlnorm(boot_size - n1, par[4], par[5])
      } else {
        xb[z_b == 1] <- rnorm(n1, par[2], par[3]); xb[z_b == 0] <- rnorm(boot_size - n1, par[4], par[5])
      }
    } else xb <- sample(x, boot_size, TRUE)

    yb <- if (family == "lognormal") log(xb) else xb
    if (length(unique(yb)) < 3L || !is.finite(sd(yb)) || sd(yb) <= 0) return(rep(NA_real_, 5))
    bnd <- if (bounds_user) list(lower = lower0, upper = upper0)
           else .bounds_raw(xb, family, scale_range, p_range)

    if (refit == "local") {
      r <- .local_refine(par, loglik_fn, xb, bnd$lower, bnd$upper)
      if (!r$ok) return(rep(NA_real_, 5))
      return(order_components(r$par))
    }
    dm <- suppressWarnings(
      .run_demulti(loglik_fn, xb, bnd$lower, bnd$upper,
                   NP = dc$NP, itermax = dc$itermax, reltol = dc$reltol,
                   steptol = dc$steptol, F = dc$F, CR = dc$CR, strategy = dc$strategy,
                   parallelType = 0, packages = "stats", parVar = NULL,
                   n_runs = dc$n_runs, quiet = 0))
    r <- .local_refine(dm$best_fit, loglik_fn, xb, bnd$lower, bnd$upper)
    order_components(if (r$ok) r$par else dm$best_fit)
  }

  if (quiet == 0) {
    op_pb <- pbapply::pboptions(type = "none")   # suppress the progress bar
    on.exit(pbapply::pboptions(op_pb), add = TRUE)
  }
  cl <- if (parallelType <= 1) 1 else parallelType
  ests_list <- pbapply::pblapply(seq_len(B), FUN_boot, cl = cl)
  ests <- do.call(rbind, ests_list)
  colnames(ests) <- .par_names

  ests_clean <- ests[stats::complete.cases(ests), , drop = FALSE]
  n_ok <- nrow(ests_clean)
  if (n_ok < 2L) stop("fewer than 2 bootstrap replicates converged; cannot summarize", call. = FALSE)
  if (n_ok < 0.9 * B)
    warning(sprintf("only %d of %d bootstrap replicates converged", n_ok, B), call. = FALSE)
  alpha <- 1 - ci_level
  ci <- apply(ests_clean, 2, quantile, probs = c(alpha / 2, 1 - alpha / 2), na.rm = TRUE)
  med <- apply(ests_clean, 2, median); mn <- colMeans(ests_clean)

  out <- list(ests_clean = ests_clean, central = if (center == "median") med else mn,
              center = center, mean = mn, median = med, ci = ci, family = family,
              B = B, n_success = n_ok, n_failed = B - n_ok, ci_level = ci_level,
              refit = refit, parametric = parametric, boot_size = boot_size)
  class(out) <- "demixr_boot"
  out
}

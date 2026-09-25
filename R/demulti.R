#' Internal helper: repeated DEoptim runs for a mixture log-likelihood
#' @noRd
.run_demulti <- function(loglik_fn, x, lower, upper,
                         NP = 100, itermax = 10000, reltol = 5e-6, steptol = 50,
                         F = 0.8, CR = 0.9, strategy = 2, parallelType = 0,
                         packages = c("stats"), parVar = NULL,
                         n_runs = 20, quiet = 2, family = NULL,
                         scale_ratio = 0) {

  DE_list <- vector("list", n_runs)
  bestvals <- rep(NA_real_, n_runs)

  # DEoptim's parallelType = 1 uses PSOCK workers. Such workers do not inherit
  # DEmixR's namespace, so an objective closure that refers to internal
  # DEmixR functions (e.g. .mix_loglik) fails with "could not find function".
  # Build a self-contained worker objective whose environment contains only the
  # scalar settings needed for the calculation. This preserves the numerical
  # objective while making it safe for PSOCK workers.
  if (parallelType == 1) {
    if (is.null(family))
      stop("family must be supplied when parallelType = 1", call. = FALSE)
    worker_env <- new.env(parent = baseenv())
    worker_env$family <- family
    worker_env$scale_ratio <- scale_ratio
    worker_ll <- function(par, x) {
      p <- par[1]; m1 <- par[2]; s1 <- par[3]; m2 <- par[4]; s2 <- par[5]
      if (!is.finite(p) || !is.finite(s1) || !is.finite(s2) ||
          p <= 0 || p >= 1 || s1 <= 0 || s2 <= 0) return(-1e12)
      ldens <- function(z, m, s) {
        if (family == "lognormal") stats::dlnorm(z, m, s, log = TRUE)
        else stats::dnorm(z, m, s, log = TRUE)
      }
      a <- log(p) + ldens(x, m1, s1)
      b <- log1p(-p) + ldens(x, m2, s2)
      m <- pmax(a, b)
      ll <- sum(m + log(exp(a - m) + exp(b - m)))
      if (!is.finite(ll)) return(-1e12)
      if (scale_ratio > 0) {
        ratio <- min(s1, s2) / max(s1, s2)
        ll <- ll - 1e4 * length(x) * max(0, scale_ratio - ratio)^2
      }
      if (is.finite(ll)) ll else -1e12
    }
    environment(worker_ll) <- worker_env
    objective_env <- new.env(parent = baseenv())
    objective_env$worker_ll <- worker_ll
    objective_env$x <- x
    worker_objective <- function(par) -worker_ll(par, x)
    environment(worker_objective) <- objective_env
    worker_fn <- worker_objective
  } else {
    worker_fn <- function(par) -loglik_fn(par, x)
  }

  pb_tick <- function(i) NULL
  if (quiet == 2) {
    pb_txt <- txtProgressBar(min = 0, max = n_runs, char = '+', style = 3)
    pb_tick <- function(i) setTxtProgressBar(pb_txt, i)
  }

  for (i in seq_len(n_runs)) {
    ctrl <- DEoptim::DEoptim.control(NP = NP, itermax = itermax,
                                     reltol = reltol, steptol = steptol,
                                     F = F, CR = CR, strategy = strategy,
                                     trace = ifelse(quiet == 1, TRUE, FALSE),
                                     parallelType = parallelType,
                                     packages = packages, parVar = parVar)
    res <- DEoptim::DEoptim(fn = worker_fn, lower = lower, upper = upper,
                            control = ctrl)
    DE_list[[i]] <- res
    bestvals[i] <- res$optim$bestval
    if (quiet == 1) message(sprintf("Run %3d bestval = %g", i, bestvals[i]))
    if (quiet == 2) pb_tick(i)
  }
  if (quiet == 2) close(pb_txt)

  best_run <- which.min(bestvals)
  best_fit <- DE_list[[best_run]]$optim$bestmem
  list(best_run = best_run, bestvals = bestvals, best_fit = best_fit)
}

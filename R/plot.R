# ---------- plots ----------
# empirical probabilities and fitted-normal CDF values for a P-P plot
.pp_points <- function(x) list(x = ppoints(length(x)), y = pnorm(sort(x), mean(x), sd(x)))

# CHANGED in 0.3.0: the "pp" panel is now a proper normal P-P plot (0.2.0
# plotted the sorted ECDF values against the observation index, which is a
# straight line for ANY data set); new "logpp" panel; documentation states
# that these plots are exploratory only.

#' Preliminary diagnostic plots
#'
#' Exploratory displays of the data before fitting. The Q-Q and P-P panels
#' compare the data with a \emph{single} normal (or lognormal, for the
#' \code{"log"} panels) distribution. A two-component mixture is not itself
#' normal, so curvature in these plots is expected and they do not validate or
#' refute the assumed component family. To assess a fitted mixture use
#' \code{plot(fit, which = "pit")} or \code{plot(fit, which = "qq")}.
#'
#' @param x numeric vector
#' @param which character vector: "hist", "qq", "pp", "logqq", "logpp"
#' @param hist_bins number of bins for histogram
#' @param col_hist color for histogram
#' @param col_density color for the kernel-density curve drawn over the
#'   histogram. Set to \code{NA} to omit the density curve entirely; in that
#'   case the histogram title is \code{"Histogram"} instead of
#'   \code{"Histogram with density"}.
#' @param col_qq color for qq points
#' @param col_line color for lines in "qq", "pp", "logqq" plots
#' @return no return value, called for side effects (generating plots)
#' @export
#' @examples
#' set.seed(1)
#' x <- c(rnorm(150, 0, 1), rnorm(50, 4, 1))
#' prelim_plots(x, c("hist", "qq"), hist_bins = 15)
#'
#' # Histogram without the kernel-density overlay (title becomes "Histogram")
#' prelim_plots(x, "hist", col_density = NA)
prelim_plots <- function(x, which = c("hist"), hist_bins = 60,
                         col_hist = "gray85", col_density = "darkorange",
                         col_qq = "gray60", col_line = "darkorange") {
  which <- match.arg(which, choices = c("hist", "qq", "pp", "logqq", "logpp"), several.ok = TRUE)
  np <- length(which); op <- par(no.readonly = TRUE); on.exit(par(op))
  nrow <- if (np <= 2) 1 else ceiling(np / 2); par(mfrow = c(nrow, min(2, np)))
  if ("hist" %in% which) {
    draw_density <- !is.na(col_density)
    hist(x, breaks = hist_bins, col = col_hist,
         main = if (draw_density) "Histogram with density" else "Histogram",
         xlab = "x", freq = FALSE)
    if (draw_density) lines(density(x, na.rm = TRUE), col = col_density, lwd = 2)
  }
  if ("qq" %in% which) {
    qqnorm(x, main = "QQ-plot (Normal)", col = col_qq)
    qqline(x, col = col_line, lwd = 2)
  }
  if ("pp" %in% which) {
    pp <- .pp_points(x)
    plot(pp$x, pp$y, main = "PP-plot (Normal)",
         xlab = "Empirical probability", ylab = "Normal CDF at sorted x",
         col = col_qq)
    abline(0, 1, col = col_line, lwd = 2)
  }
  if ("logqq" %in% which) {
    if (any(x <= 0)) stop("logqq requires positive x")
    lx <- log(x)
    qqnorm(lx, main = "QQ-plot (log x)", col = col_qq)
    qqline(lx, col = col_line, lwd = 2)
  }
  if ("logpp" %in% which) {
    if (any(x <= 0)) stop("logpp requires positive x")
    pp <- .pp_points(log(x))
    plot(pp$x, pp$y, main = "PP-plot (log x)",
         xlab = "Empirical probability", ylab = "Normal CDF at sorted log x",
         col = col_qq)
    abline(0, 1, col = col_line, lwd = 2)
  }
}

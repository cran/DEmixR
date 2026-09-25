#' @importFrom graphics abline hist lines par
#' @importFrom stats approx density dlnorm dnorm median optim plnorm pnorm plogis ppoints qqline qqnorm quantile rbinom rlnorm rnorm sd
#' @importFrom utils setTxtProgressBar txtProgressBar
NULL

# Declare 'xx' as a known symbol to silence a false-positive NOTE from
# R CMD check ("no visible binding for global variable 'xx'"). This arises
# because plot.demixr_fit() uses curve(..., xname = "xx"), whose
# non-standard evaluation is not recognized by the static code checker.
# 'xx' is never a real global variable; it exists only inside curve()'s
# internal expression substitution at runtime.
utils::globalVariables("xx")

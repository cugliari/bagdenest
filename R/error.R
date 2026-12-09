#' Estimation error criteria
#'
#' Quadratic error (integrated squared error on the evaluation grid, taken as
#' a mean of squared differences) and log-likelihood of an estimate.
#'
#' @param obs true density values on the evaluation points.
#' @param prev estimated density values on the same points.
#' @param digits number of significant digits of the result; `NULL` disables
#'   rounding.
#'
#' @return numeric vector `c(ise, loglik)`. `ise` ignores `NA`s. `loglik` is
#'   `sum(log(prev))` over non-missing values and is `-Inf` as soon as one
#'   estimate is `<= 0` (the estimator assigns zero density to a point).
#' @references
#' Bourel, M. and Cugliari, J. (2019). Bagging of density estimators.
#' *Computational Statistics*, 34(4), 1849-1869.
#' \doi{10.1007/s00180-019-00889-9}
#' @examples
#' x <- seq(-3, 3, length.out = 50)
#' error(dnorm(x), dnorm(x, sd = 1.1))
#' @export
error <- function(obs, prev, digits = 3) {
  er1 <- mean((obs - prev)^2, na.rm = TRUE)
  er2 <- if (any(prev <= 0, na.rm = TRUE)) {
    -Inf
  } else {
    sum(log(prev), na.rm = TRUE)
  }
  res <- c(er1, er2)
  if (is.null(digits)) res else signif(res, digits)
}

#' Confidence band with a histogram (Wasserman's construction)
#'
#' Builds a histogram with `nbr` bins and a band on the square-root scale of
#' half-width `cc = qnorm(1 - alpha / (2 m)) * sqrt(m / n)`, with `m` the
#' number of bins and `n` the sample size, evaluated on the test grid.
#'
#' @param data list with the training sample `data$train` and the evaluation
#'   grid `data$test`, e.g. as returned by [gendata()].
#' @param alpha significance level (`1 - alpha` nominal coverage, Bonferroni
#'   corrected over the `m` bins).
#' @param nbr number of bins of the histogram.
#' @param plot logical, draw the histogram and the band.
#' @param ... further arguments passed to [graphics::hist()].
#'
#' @details The constant `cc` is implemented as in the original code of the
#'   package. The band in Wasserman (2006, histogram confidence band on
#'   `[0, 1]`) may use half of this value and assumes a support of length one;
#'   the constant could not be verified against the source here, so treat the
#'   coverage as approximate.
#'
#' @return A list with `punctual` (histogram density on `data$test`) and `tube`
#'   (2-row matrix `ln2`, `un2` with the lower and upper bounds).
#' @references
#' Wasserman, L. (2006). *All of Nonparametric Statistics*. Springer.
#'
#' Bourel, M. and Cugliari, J. (2019). Bagging of density estimators.
#' *Computational Statistics*, 34(4), 1849-1869.
#' \doi{10.1007/s00180-019-00889-9}
#' @examples
#' set.seed(1)
#' d <- gendata(1, 100)
#' str(tube_wass(d))
#' @export
tube_wass <- function(data, alpha = 0.1, nbr = 50, plot = FALSE, ...) {
  check_data(data)
  xb <- data$train
  n  <- length(xb)

  hs <- hist(xb, breaks = mybreaks(xb, nbr),
             warn.unused = FALSE, probability = TRUE, plot = plot, ...)

  m  <- length(hs$counts)
  cc <- qnorm(p = 1 - alpha / 2 / m) * sqrt(m / n)

  hs2 <- predict_hist(hs, data$test)

  ln2 <- pmax(sqrt(hs2) - cc, 0)^2
  un2 <- (sqrt(hs2) + cc)^2

  if (plot) {
    lines(data$test, ln2, type = "s", col = 4, lwd = 2)
    lines(data$test, un2, type = "s", col = 4, lwd = 2)
  }

  list(punctual = hs2, tube = rbind(ln2, un2))
}

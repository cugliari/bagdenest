#' Prediction with a histogram
#'
#' Evaluates the density of a histogram object on a set of points. Points
#' outside the histogram support get density 0. Bins are right-closed, as in
#' [graphics::hist()] (the first bin includes its lower bound).
#'
#' @param hh a histogram object, as returned by [graphics::hist()].
#' @param x numeric vector of evaluation points.
#'
#' @return numeric vector of density values, same length as `x` (`NA` where
#'   `x` is `NA`).
#' @references
#' Bourel, M. and Cugliari, J. (2019). Bagging of density estimators.
#' *Computational Statistics*, 34(4), 1849-1869.
#' \doi{10.1007/s00180-019-00889-9}
#' @examples
#' set.seed(1)
#' h <- hist(rnorm(100), plot = FALSE)
#' predict_hist(h, c(-1, 0, 1, 10))
#' @export
predict_hist <- function(hh, x) {
  breaks <- hh$breaks
  nb     <- length(breaks)
  pos    <- findInterval(x, breaks, left.open = TRUE, rightmost.closed = TRUE)
  res    <- numeric(length(x))
  ok     <- !is.na(pos) & pos >= 1L & pos < nb
  res[ok] <- hh$density[pos[ok]]
  res[is.na(pos)] <- NA_real_
  res
}

#' Density estimation with bagged histograms (BagHist)
#'
#' Estimates the density of a univariate sample. Bootstrap samples are drawn
#' from the data; for each one a histogram is computed with a number of bins
#' chosen by [bropt()]. The estimate is the average of the histograms.
#'
#' @param xx numeric vector (at least 2 finite values).
#' @param grid numeric vector of evaluation points.
#' @param B number of bootstrap samples (integer >= 1).
#'
#' @return numeric vector with the density estimated over `grid`.
#' @references
#' Bourel, M. and Cugliari, J. (2019). Bagging of density estimators.
#' *Computational Statistics*, 34(4), 1849-1869.
#' \doi{10.1007/s00180-019-00889-9}
#' @seealso [BagHistfp()], [Bagkde()]
#' @export
#' @examples
#' set.seed(1)
#' x <- rnorm(100)
#' BagHist(x, seq(-6, 6, length.out = 100), B = 50)
BagHist <- function(xx, grid, B = 10) {
  check_sample(xx)
  check_B(B)
  n   <- length(xx)
  fin <- 0
  for (i in seq_len(B)) {
    xb  <- xx[sample(n, replace = TRUE)]
    nbr <- bropt(xb)$opt
    hs2 <- hist(xb, breaks = mybreaks(xb, nbr), plot = FALSE,
                warn.unused = FALSE)
    fin <- fin + predict_hist(hs2, grid)
  }
  fin / B
}

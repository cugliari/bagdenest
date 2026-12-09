#' Density estimation with bagged kernel density estimators (Bagkde)
#'
#' Builds kernel density estimators from bootstrap samples of the data and
#' averages the estimates.
#'
#' @param xx numeric vector (at least 2 finite values).
#' @param grid numeric vector of evaluation points.
#' @param B number of bootstrap samples (integer >= 1).
#' @param bw bandwidth selector, a function returning a single bandwidth from
#'   a numeric vector. Defaults to [stats::bw.ucv()], which may warn that the
#'   minimum occurred at one end of the range on samples with ties.
#'
#' @return numeric vector with the density estimated over `grid`.
#' @references
#' Bourel, M. and Cugliari, J. (2019). Bagging of density estimators.
#' *Computational Statistics*, 34(4), 1849-1869.
#' \doi{10.1007/s00180-019-00889-9}
#' @seealso [BagHist()], [BagHistfp()]
#' @export
#' @examples
#' set.seed(1)
#' x <- rnorm(100)
#' Bagkde(x, seq(-3, 3, length.out = 7), B = 10, bw = stats::bw.nrd0)
Bagkde <- function(xx, grid, B = 10, bw = bw.ucv) {
  check_sample(xx)
  check_B(B)
  n  <- length(xx)
  kk <- 0
  for (i in seq_len(B)) {
    xb  <- xx[sample(n, replace = TRUE)]
    h <- suppressWarnings(bw(xb))
    kk0 <- ks::kde(xb, h = h, eval.points = grid)$estimate
    kk  <- kk + kk0
  }
  kk / B
}

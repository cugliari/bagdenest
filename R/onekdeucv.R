#' Kernel density estimation with kernel density estimator on one sample
#'
#' Gaussian kernel density estimate computed with [ks::kde()], with the
#' bandwidth selected by unbiased (least-squares) cross-validation by default.
#'
#' @param xx numeric data vector (at least 2 finite values).
#' @param grid numeric vector of evaluation points.
#' @param bw bandwidth selector, a function taking the data and returning a
#'   single bandwidth. Defaults to [stats::bw.ucv()].
#'
#' @return numeric vector with the density estimated over `grid`.
#' @references
#' Bourel, M. and Cugliari, J. (2019). Bagging of density estimators.
#' *Computational Statistics*, 34(4), 1849-1869.
#' \doi{10.1007/s00180-019-00889-9}
#' @examples
#' set.seed(1)
#' onekdeucv(rnorm(100), seq(-3, 3, length.out = 7))
#' @export
onekdeucv <- function(xx, grid, bw = bw.ucv) {
  check_sample(xx)
  ks::kde(xx, h = suppressWarnings(bw(xx)), eval.points = grid)$estimate
}

#' Variability band with bagged kernel density estimators
#'
#' At each of `B` steps a bootstrap sample of the training data is drawn, a
#' kernel density estimator is built and evaluated on the test grid. The
#' estimates are aggregated and a variability band is obtained with
#' [baseboot()].
#'
#' @inheritParams tube_hist
#' @param bw bandwidth selector, see [Bagkde()].
#'
#' @return A list with `punctual`, `bunch` and `tube`, see [tube_hist()].
#' @references
#' Bourel, M. and Cugliari, J. (2019). Bagging of density estimators.
#' *Computational Statistics*, 34(4), 1849-1869.
#' \doi{10.1007/s00180-019-00889-9}
#' @examples
#' set.seed(1)
#' d <- gendata(1, 100)
#' str(tube_KDE(d, B = 10, bw = stats::bw.nrd0))
#' @export
tube_KDE <- function(data, B = 10, conf = c(0.05, 0.95), bw = bw.ucv) {
  check_data(data)
  check_B(B, 2L)

  xx   <- data$train
  grid <- data$test
  n    <- length(xx)
  mat  <- matrix(ncol = length(grid), nrow = B)

  for (i in seq_len(B)) {
    xb <- xx[sample(n, replace = TRUE)]
    mat[i, ] <- onekdeucv(xx = xb, grid = grid, bw = bw)
  }

  punctual <- colMeans(mat, na.rm = TRUE)
  tube     <- baseboot(grid, punctual, mat, conf = conf)

  list(punctual = punctual, bunch = mat, tube = tube)
}

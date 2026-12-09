#' Variability band with bagged frequency polygons
#'
#' At each of `B` steps a bootstrap sample of the training data is drawn, a
#' frequency polygon built on a histogram with `nbr` bins is evaluated on the
#' test grid (0 outside its support). The estimates are aggregated and a
#' variability band is obtained with [baseboot()].
#'
#' @inheritParams tube_hist
#'
#' @return A list with `punctual`, `bunch` and `tube`, see [tube_hist()].
#' @references
#' Bourel, M. and Cugliari, J. (2019). Bagging of density estimators.
#' *Computational Statistics*, 34(4), 1849-1869.
#' \doi{10.1007/s00180-019-00889-9}
#' @examples
#' set.seed(1)
#' d <- gendata(1, 100)
#' str(tube_fp(d, B = 20))
#' @export
tube_fp <- function(data, nbr = 50, B = 10, conf = c(0.05, 0.95)) {
  check_data(data)
  check_B(B, 2L)

  xx   <- data$train
  grid <- data$test
  n    <- length(xx)
  mat  <- matrix(ncol = length(grid), nrow = B)

  for (i in seq_len(B)) {
    xb   <- xx[sample(n, replace = TRUE)]
    brks <- mybreaks(xb, nbr)
    hs2  <- hist(xb, breaks = brks, plot = FALSE)

    mids  <- hs2$mids
    delta <- diff(brks)[1]

    newmids <- c(min(mids) - delta, mids, max(mids) + delta)

    mat[i, ] <- approxfun(x = newmids, y = c(0, hs2$density, 0))(grid)
  }
  # grid points beyond the polygon support have zero density
  mat[is.na(mat)] <- 0

  punctual <- colMeans(mat, na.rm = TRUE)
  tube     <- baseboot(grid, punctual, mat, conf = conf)

  list(punctual = punctual, bunch = mat, tube = tube)
}

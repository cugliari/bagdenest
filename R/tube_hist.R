#' Variability band with bagged histograms
#'
#' At each of `B` steps a bootstrap sample of the training data is drawn, a
#' histogram with `nbr` bins is built and evaluated on the test grid. The
#' estimates are aggregated and a variability band is obtained with
#' [baseboot()].
#'
#' @param data list with the training sample `data$train` and the evaluation
#'   grid `data$test` (sorted), e.g. as returned by [gendata()].
#' @param nbr number of bins of each histogram.
#' @param B number of bootstrap replications (integer >= 2).
#' @param conf lower and upper quantile probabilities of the band.
#'
#' @return A list with `punctual` (aggregated estimate on `data$test`),
#'   `bunch` (`B` x length(`data$test`) matrix of replicates) and `tube`
#'   (2-row matrix with the lower and upper bounds).
#' @references
#' Bourel, M. and Cugliari, J. (2019). Bagging of density estimators.
#' *Computational Statistics*, 34(4), 1849-1869.
#' \doi{10.1007/s00180-019-00889-9}
#' @examples
#' set.seed(1)
#' d <- gendata(1, 100)
#' str(tube_hist(d, B = 20))
#' @export
tube_hist <- function(data, nbr = 50, B = 10, conf = c(0.05, 0.95)) {
  check_data(data)
  check_B(B, 2L)

  xx   <- data$train
  grid <- data$test
  n    <- length(xx)
  mat  <- matrix(ncol = length(grid), nrow = B)

  for (i in seq_len(B)) {
    xb  <- xx[sample(n, replace = TRUE)]
    hs2 <- hist(xb, breaks = mybreaks(xb, nbr), plot = FALSE)
    mat[i, ] <- predict_hist(hh = hs2, x = grid)
  }

  punctual <- colMeans(mat, na.rm = TRUE)
  tube     <- baseboot(grid, punctual, mat, conf = conf)

  list(punctual = punctual, bunch = mat, tube = tube)
}

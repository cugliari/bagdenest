#' Variability band from bootstrap replicates
#'
#' Computes a pointwise band around a density estimate from bootstrap
#' replicates: the lower and upper bounds are `pointwise` plus the `conf`
#' quantiles of the deviations (replicate - `pointwise`). It describes the
#' variability of the estimator; it is not a bias-corrected confidence
#' interval for the true density.
#'
#' @param x evaluation points (only used for plotting).
#' @param pointwise numeric vector with the pointwise density estimate.
#' @param bunch matrix of bootstrap replicates of the estimate, one replicate
#'   per row and one evaluation point per column (at least 2 rows).
#' @param conf lower and upper quantile probabilities.
#' @param plot logical, draw the replicates and the band.
#'
#' @return a 2-row matrix (`Linf`, `Lsup`) with the lower and upper bounds.
#' @references
#' Bourel, M. and Cugliari, J. (2019). Bagging of density estimators.
#' *Computational Statistics*, 34(4), 1849-1869.
#' \doi{10.1007/s00180-019-00889-9}
#' @examples
#' set.seed(1)
#' bunch <- matrix(rnorm(50 * 5, mean = 1), nrow = 50)
#' baseboot(1:5, rep(1, 5), bunch)
#' @export
baseboot <- function(x, pointwise, bunch, conf = c(0.05, 0.95), plot = FALSE) {
  bunch <- as.matrix(bunch)
  if (nrow(bunch) < 2L) {
    stop("`bunch` needs at least 2 bootstrap replicates (rows)", call. = FALSE)
  }
  if (ncol(bunch) != length(pointwise)) {
    stop("`pointwise` must have one value per column of `bunch`",
         call. = FALSE)
  }

  err <- sweep(bunch, 2, pointwise)
  CI  <- matrix(apply(err, 2, quantile, probs = conf), nrow = length(conf))

  Linf <- pointwise + CI[1, ]
  Lsup <- pointwise + CI[2, ]

  if (plot) plotbunch(x, pointwise, t(bunch), Linf, Lsup)

  rbind(Linf, Lsup)
}

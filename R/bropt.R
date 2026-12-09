#' Optimal number of histogram bins
#'
#' Chooses the number of bins in `2:(5 * floor(sqrt(n)))` minimising the
#' leave-one-out (cross-validation) risk estimate of the histogram.
#'
#' @param x numeric vector of observations (at least 2, finite).
#'
#' @return A list with element `opt`, the optimal number of bins.
#' @references
#' Wasserman, L. (2006). *All of Nonparametric Statistics*. Springer.
#' (Section 6.2, cross-validation for histograms.)
#'
#' Bourel, M. and Cugliari, J. (2019). Bagging of density estimators.
#' *Computational Statistics*, 34(4), 1849-1869.
#' \doi{10.1007/s00180-019-00889-9}
#' @examples
#' set.seed(1)
#' bropt(rnorm(100))
#' @export
bropt <- function(x) {
  check_sample(x, "x")
  Mgrid <- 2:max(2L, 5 * floor(sqrt(length(x))))
  J     <- numeric(length(Mgrid))
  for (m in seq_along(Mgrid)) {
    J[m] <- riskhist(obs = x, Mgrid[m], xlim = c(min(x) - 0.5, max(x) + 0.5))
  }
  list(opt = Mgrid[which.min(J)])
}

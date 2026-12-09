#' Breaks for a density estimator
#'
#' Equispaced breaks spanning the range of the data. If all observations are
#' equal, a unit-width interval centred on that value is used.
#'
#' @param x numeric data vector.
#' @param nbr number of bins.
#'
#' @return numeric vector of `nbr + 1` breaks.
#' @references
#' Bourel, M. and Cugliari, J. (2019). Bagging of density estimators.
#' *Computational Statistics*, 34(4), 1849-1869.
#' \doi{10.1007/s00180-019-00889-9}
#' @examples
#' mybreaks(c(0, 1), 4)
#' @export
mybreaks <- function(x, nbr) {
  check_sample(x, "x", min_n = 1L)
  mx <- min(x)
  Mx <- max(x)
  if (Mx == mx) {
    mx <- mx - 0.5
    Mx <- Mx + 0.5
  }
  seq(mx, Mx, (Mx - mx) / nbr)
}

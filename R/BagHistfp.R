#' Density estimation with bagged frequency polygons (BagHistFP)
#'
#' For each bootstrap sample of the data, a histogram and a frequency polygon
#' are computed, each with its own cross-validated number of bins
#' ([bropt()] and the frequency-polygon analogue). The estimates are averaged
#' over the bootstrap samples.
#'
#' @param xx numeric vector (at least 2 finite values).
#' @param grid numeric vector of evaluation points.
#' @param B number of bootstrap samples (integer >= 1).
#'
#' @return A list with two numeric vectors evaluated over `grid`:
#'   `bhfp`, the bagged frequency polygon, and `bh`, the bagged histogram.
#' @references
#' Bourel, M. and Cugliari, J. (2019). Bagging of density estimators.
#' *Computational Statistics*, 34(4), 1849-1869.
#' \doi{10.1007/s00180-019-00889-9}
#' @seealso [BagHist()], [Bagkde()]
#' @export
#' @examples
#' set.seed(1)
#' x <- rnorm(100)
#' fit <- BagHistfp(x, seq(-6, 6, length.out = 100), B = 50)
#' str(fit)
BagHistfp <- function(xx, grid, B = 10) {
  check_sample(xx)
  check_B(B)
  n    <- length(xx)
  fin  <- 0
  fin2 <- 0
  for (i in seq_len(B)) {
    xb    <- xx[sample(n, replace = TRUE)]
    nbr   <- bropt(xb)$opt
    nbrfp <- broptfp(xb)$opt
    hs  <- hist(xb, breaks = mybreaks(xb, nbr), plot = FALSE,
                warn.unused = FALSE)
    hs2 <- hist(xb, breaks = mybreaks(xb, nbrfp), plot = FALSE,
                warn.unused = FALSE)
    m <- hs2$mids
    h <- m[2] - m[1]
    m <- c(m[1] - h, m, m[length(m)] + h)
    d <- c(0, hs2$density, 0)
    fin  <- fin + approxfun(x = m, y = d, yright = 0, yleft = 0)(grid)
    fin2 <- fin2 + predict_hist(hs, grid)
  }

  list(bhfp = fin / B, bh = fin2 / B)
}

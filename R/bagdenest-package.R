#' bagdenest: Bagging of Density Estimators
#'
#' Density estimation by averaging classical density estimators (histogram,
#' frequency polygon and kernel density estimator) computed over bootstrap
#' samples of the data, as proposed by Bourel and Cugliari (2019), together
#' with tools to build variability bands and to simulate test densities.
#'
#' @section Main functions:
#' \itemize{
#'   \item [BagHist()], [BagHistfp()], [Bagkde()]: bagged estimators.
#'   \item [tube_hist()], [tube_fp()], [tube_KDE()], [tube_KDEsm()],
#'     [tube_wass()]: variability / confidence bands.
#'   \item [gendata()]: simulated train/test samples from 21 reference
#'   densities.
#'   \item [error()]: ISE and log-likelihood criteria.
#' }
#'
#' @references
#' Bourel, M. and Cugliari, J. (2019). Bagging of density estimators.
#' *Computational Statistics*, 34(4), 1849-1869.
#' \doi{10.1007/s00180-019-00889-9}
#'
#' @importFrom graphics hist lines matplot
#' @importFrom stats approxfun bw.ucv dbeta dchisq dexp dnorm dt dunif qnorm
#'   quantile rbeta rchisq rexp rnorm rt runif
#' @keywords internal
"_PACKAGE"

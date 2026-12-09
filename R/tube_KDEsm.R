#' Variability band with a smooth kernel density estimator
#'
#' Fits a kernel density estimator with [sm::sm.density()] and returns its
#' variability band. The band level is fixed by `sm` (a band of two standard
#' errors around the estimate) and cannot be changed here.
#'
#' @param data list with the training sample `data$train` and the evaluation
#'   grid `data$test`, e.g. as returned by [gendata()].
#' @param bw bandwidth selector, see [Bagkde()].
#'
#' @details Requires the suggested package \pkg{sm}.
#'
#' @return A list with `punctual` (density estimate on `data$test`) and `tube`
#'   (2-row matrix with the lower and upper bounds).
#' @references
#' Bowman, A. W. and Azzalini, A. (1997). *Applied Smoothing Techniques for
#' Data Analysis*. Oxford University Press.
#'
#' Bourel, M. and Cugliari, J. (2019). Bagging of density estimators.
#' *Computational Statistics*, 34(4), 1849-1869.
#' \doi{10.1007/s00180-019-00889-9}
#' @examples
#' if (requireNamespace("sm", quietly = TRUE)) {
#'   set.seed(1)
#'   d <- gendata(1, 100)
#'   str(tube_KDEsm(d, bw = stats::bw.nrd0))
#' }
#' @export
tube_KDEsm <- function(data, bw = bw.ucv) {
  need_pkg("sm", "by tube_KDEsm()")
  check_data(data)
  fit <- sm::sm.density(data$train, h = bw(data$train), display = "none",
                        eval.grid = TRUE, eval.points = data$test)
  list(punctual = fit$estimate,
       tube = rbind(fit$lower, fit$upper))
}

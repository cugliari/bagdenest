#' Simulated train/test data from reference densities
#'
#' Draws a training sample and a test sample from one of 21 reference
#' densities, and returns the true density on the test points. The test
#' sample is sorted and restricted to `(min(train), max(train)]`, so it can
#' contain fewer than `n` points.
#'
#' @param nummodel integer in 1:21 selecting the density:
#' \tabular{rl}{
#'   1 \tab standard normal\cr
#'   2 \tab exponential(1)\cr
#'   3 \tab chi-squared, 10 df\cr
#'   4 \tab Student t, 4 df\cr
#'   5 \tab 0.5 N(-1, 0.3) + 0.5 N(1, 0.3)\cr
#'   6 \tab 0.25 N(-3, 0.5) + 0.5 N(0, 1) + 0.25 N(3, 0.5)\cr
#'   7 \tab 0.55 N(-3, 0.5) + 0.35 N(0, 1) + 0.10 N(3, 0.5)\cr
#'   8 \tab claw (benchden density 23)\cr
#'   9 \tab smooth comb (benchden density 24)\cr
#'   10 \tab DENS2 (Rigollet): 0.5 N(0, 1) + 14 uniform bumps\cr
#'   11 \tab triangular on [0, 2], mode 1\cr
#'   12 \tab beta(2, 5)\cr
#'   13 \tab uniform(0, 1)\cr
#'   14 \tab kurtotic (nor1mix `MW.nm4`)\cr
#'   15 \tab asymmetric claw (`MW.nm12`)\cr
#'   16 \tab asymmetric double claw (`MW.nm13`)\cr
#'   17 \tab smooth comb (`MW.nm14`)\cr
#'   18 \tab discrete comb (`MW.nm15`)\cr
#'   19 \tab distant bimodal (`MW.nm16`)\cr
#'   20 \tab DENS1 (Rigollet): 0.5 N(0, 1) + 10 uniform bumps\cr
#'   21 \tab 0.5 U(-2, -1) + 0.5 U(1, 2)
#' }
#' @param n sample size.
#'
#' @details Models 8 and 9 need the suggested package \pkg{benchden}; models
#'   14 to 19 need \pkg{nor1mix}. Mixture components receive exactly
#'   `n * weight` points (largest-remainder rounding), so the training sample
#'   always has `n` points.
#'
#' @return A list with the training sample `train`, the sorted test sample
#'   `test` and the true density values `dobs` at `test`.
#' @references
#' Bourel, M. and Cugliari, J. (2019). Bagging of density estimators.
#' *Computational Statistics*, 34(4), 1849-1869.
#' \doi{10.1007/s00180-019-00889-9}
#'
#' Berlinet, A. and Devroye, L. (1994). A comparison of kernel density
#' estimates. *Publications de l'Institut de Statistique de l'Universite de
#' Paris*, 38(3), 3-59. (`benchden` densities.)
#'
#' Marron, J. S. and Wand, M. P. (1992). Exact mean integrated squared error.
#' *The Annals of Statistics*, 20(2), 712-736. (`nor1mix` densities.)
#' @export
#' @examples
#' set.seed(1)
#' d <- gendata(1, 100)
#' str(d)
gendata <- function(nummodel = 1, n = 100) {
  if (!is.numeric(nummodel) || length(nummodel) != 1L ||
      !nummodel %in% 1:21) {
    stop("`nummodel` must be an integer between 1 and 21", call. = FALSE)
  }
  if (!is.numeric(n) || length(n) != 1L || is.na(n) || n < 1) {
    stop("`n` must be a positive number", call. = FALSE)
  }
  n <- floor(n)

  model <- gendata_model(nummodel)
  train <- model$r(n)
  minm  <- min(train)
  maxm  <- max(train)
  test  <- sort(model$r(n))
  test  <- test[(test <= maxm) & (test > minm)]

  list(train = train, test = test, dobs = model$d(test))
}

# Sampler `r(n)` and density `d(x)` of reference model `k`.
gendata_model <- function(k) {
  mix_norm <- function(w, mu, sd) {
    list(
      r = function(n) {
        rmixture(n, w, Map(function(m, s) function(k) rnorm(k, m, s), mu, sd))
      },
      d = function(x) {
        dmixture(x, w, Map(function(m, s) function(z) dnorm(z, m, s), mu, sd))
      }
    )
  }
  # 0.5 N(0, 1) + equal-weight uniform bumps on (lo, up)
  bumps <- function(lo, up) {
    w <- c(0.5, rep(0.5 / length(lo), length(lo)))
    list(
      r = function(n) {
        rmixture(n, w, c(list(function(k) rnorm(k)),
                         Map(function(a, b) function(k) runif(k, a, b),
                             lo, up)))
      },
      d = function(x) {
        dmixture(x, w, c(list(dnorm),
                         Map(function(a, b) function(z) dunif(z, a, b),
                             lo, up)))
      }
    )
  }
  nor1mix_model <- function(name) {
    need_pkg("nor1mix", "by gendata() for models 14 to 19")
    obj <- getExportedValue("nor1mix", name)
    list(r = function(n) nor1mix::rnorMix(n, obj),
         d = function(x) nor1mix::dnorMix(x, obj))
  }
  benchden_model <- function(num) {
    need_pkg("benchden", "by gendata() for models 8 and 9")
    list(r = function(n) benchden::rberdev(n, num),
         d = function(x) benchden::dberdev(x, num))
  }

  switch(
    as.character(k),
    "1"  = list(r = rnorm, d = dnorm),
    "2"  = list(r = rexp, d = dexp),
    "3"  = list(r = function(n) rchisq(n, 10), d = function(x) dchisq(x, 10)),
    "4"  = list(r = function(n) rt(n, 4), d = function(x) dt(x, 4)),
    "5"  = mix_norm(c(0.5, 0.5), c(-1, 1), c(0.3, 0.3)),
    "6"  = mix_norm(c(0.25, 0.5, 0.25), c(-3, 0, 3), c(0.5, 1, 0.5)),
    "7"  = mix_norm(c(0.55, 0.35, 0.10), c(-3, 0, 3), c(0.5, 1, 0.5)),
    "8"  = benchden_model(23),
    "9"  = benchden_model(24),
    "10" = bumps(seq(0, 26 / 14, 1 / 7), seq(1 / 14, 27 / 14, 1 / 7)),
    "11" = list(r = function(n) rtriangle(n, 0, 2, 1),
                d = function(x) dtriangle(x, 0, 2, 1)),
    "12" = list(r = function(n) rbeta(n, 2, 5), d = function(x) dbeta(x, 2, 5)),
    "13" = list(r = function(n) runif(n, 0, 1),
                d = function(x) dunif(x, 0, 1)),
    "14" = nor1mix_model("MW.nm4"),
    "15" = nor1mix_model("MW.nm12"),
    "16" = nor1mix_model("MW.nm13"),
    "17" = nor1mix_model("MW.nm14"),
    "18" = nor1mix_model("MW.nm15"),
    "19" = nor1mix_model("MW.nm16"),
    "20" = bumps(seq(0, 1.8, 0.2), seq(0.1, 1.9, 0.2)),
    "21" = list(
      r = function(n) rmixture(n, c(0.5, 0.5),
                               list(function(k) runif(k, -2, -1),
                                    function(k) runif(k, 1, 2))),
      d = function(x) 0.5 * dunif(x, -2, -1) + 0.5 * dunif(x, 1, 2)
    )
  )
}

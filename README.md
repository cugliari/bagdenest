
<!-- README.md is generated from README.Rmd. Please edit that file -->

# bagdenest

<!-- badges: start -->

[![R-CMD-check](https://github.com/cugliari/bagdenest/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/cugliari/bagdenest/actions/workflows/R-CMD-check.yaml)
[![Codecov test
coverage](https://codecov.io/gh/cugliari/bagdenest/branch/master/graph/badge.svg)](https://app.codecov.io/gh/cugliari/bagdenest)
<!-- badges: end -->

The goal of *bagdenest* is to provide density estimation by averaging
classical density estimators such as the histogram, the frequency
polygon and the kernel density estimators obtained over different
bootstrap samples of the original data. It implements the methods of
Bourel and Cugliari (2019).

### Installation

The package is not yet on CRAN. Install the development version from
GitHub:

``` r
# install.packages("remotes")
remotes::install_github("cugliari/bagdenest")
```

### Example

``` r
library(bagdenest)
set.seed(1)
dd <- gendata(nummodel = 5, n = 200)
fit <- Bagkde(xx = dd$train, grid = dd$test, B = 20)
error(dd$dobs, fit)
#> [1]    0.0119 -175.0000
```

A small simulation comparing the plain and the bagged estimators:

``` r
simulations <- function(n = 100, M = 10, B = 150) {
  vec <- c(1, 3, 5, 7, 8, 11, 10, 13, 17, 19, 20, 21)
  AA <- matrix(0, nrow = length(vec), ncol = 6)
  colnames(AA) <- c("H", "FP", "Kde", "BagHist", "BagFP", "BagKde")
  rownames(AA) <- c("normal", "chi2_10", "MIX_1", "MIX_2", "CLAW", "Triangular",
                    "DENS2_rigollet", "uniforme", "SmooComb", "DistBim",
                    "DENS1_rigollet", "MIX_Unif")
  for (i in seq_len(M)) {
    A <- matrix(NA, nrow = length(vec), ncol = 6)
    for (ll in seq_along(vec)) {
      dd <- gendata(vec[ll], n)
      bopt <- bropt(dd$train)$opt
      zz <- hist(dd$train, breaks = mybreaks(dd$train, nbr = bopt), plot = FALSE)
      bhist <- BagHistfp(xx = dd$train, grid = dd$test, B)
      modelbagkde <- Bagkde(xx = dd$train, grid = dd$test, B = B)
      A[ll, ] <- c(error(dd$dobs, predict_hist(zz, dd$test))[1],
                   error(dd$dobs, approxfun(x = zz$mids, y = zz$density)(dd$test))[1],
                   error(dd$dobs, onekdeucv(dd$train, dd$test))[1],
                   error(dd$dobs, bhist$bh)[1],
                   error(dd$dobs, bhist$bhfp)[1],
                   error(dd$dobs, modelbagkde)[1])
    }
    AA <- AA + A
  }
  AA / M
}
set.seed(1)
suppressWarnings(round(simulations(n = 100, M = 2, B = 15), 3))
#>                    H    FP   Kde BagHist BagFP BagKde
#> normal         0.007 0.003 0.003   0.015 0.002  0.012
#> chi2_10        0.000 0.000 0.000   0.001 0.000  0.001
#> MIX_1          0.018 0.007 0.005   0.029 0.020  0.010
#> MIX_2          0.008 0.006 0.005   0.009 0.008  0.008
#> CLAW           0.045 0.027 0.018   0.037 0.024  0.033
#> Triangular     0.022 0.014 0.011   0.048 0.014  0.023
#> DENS2_rigollet 0.053 0.052 0.060   0.045 0.058  0.047
#> uniforme       0.019 0.012 0.101   0.366 0.025  0.158
#> SmooComb       0.018 0.014 0.012   0.022 0.020  0.014
#> DistBim        0.090 0.038 0.024   0.044 0.378  0.021
#> DENS1_rigollet 0.053 0.053 0.055   0.040 0.057  0.043
#> MIX_Unif       0.021 0.014 0.015   0.034 0.022  0.018
```

See `vignette("bagdenest")` for more.

### Citation

``` r
citation("bagdenest")
```

Bourel, M. and Cugliari, J. (2019). Bagging of density estimators.
*Computational Statistics*, 34(4), 1849-1869.
[doi:10.1007/s00180-019-00889-9](https://doi.org/10.1007/s00180-019-00889-9)

### License

GPL-3.

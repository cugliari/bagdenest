# Bagging of density estimators with bagdenest

`bagdenest` implements the bagged density estimators of Bourel and
Cugliari (2019): histograms, frequency polygons and kernel density
estimators are computed on bootstrap samples of the data and averaged.

``` r

library(bagdenest)
```

## Estimating a density

[`gendata()`](https://cugliari.github.io/bagdenest/reference/gendata.md)
simulates a training sample, a sorted test grid and the true density on
that grid, for 21 reference models (see
[`?gendata`](https://cugliari.github.io/bagdenest/reference/gendata.md)).

``` r

set.seed(2024)
d <- gendata(nummodel = 5, n = 200)
str(d)
#> List of 3
#>  $ train: num [1:200] -0.705 -0.859 -1.032 -1.064 -0.653 ...
#>  $ test : num [1:198] -1.82 -1.76 -1.48 -1.47 -1.4 ...
#>  $ dobs : num [1:198] 0.0155 0.0264 0.1884 0.1926 0.2702 ...
```

The three bagged estimators share the signature `(xx, grid, B)`:

``` r

bh  <- BagHist(d$train, d$test, B = 30)
bfp <- BagHistfp(d$train, d$test, B = 30)
bk  <- Bagkde(d$train, d$test, B = 30)

plot(d$test, d$dobs, type = "l", lwd = 2, xlab = "x", ylab = "density")
lines(d$test, bh, col = 2, type = "s")
lines(d$test, bfp$bhfp, col = 3)
lines(d$test, bk, col = 4)
legend("topright", c("truth", "BagHist", "BagHistFP", "Bagkde"),
       col = 1:4, lty = 1, lwd = c(2, 1, 1, 1), bty = "n")
```

![](bagdenest_files/figure-html/bagging-1.png)

Estimation errors (integrated squared error and log-likelihood) are
computed with
[`error()`](https://cugliari.github.io/bagdenest/reference/error.md):

``` r

error(d$dobs, bk)
#> [1]  5.06e-03 -1.71e+02
```

## Variability bands

The `tube_*()` functions return the aggregated estimate, the bootstrap
replicates and a pointwise variability band built by
[`baseboot()`](https://cugliari.github.io/bagdenest/reference/baseboot.md):

``` r

tb <- tube_hist(d, nbr = 20, B = 50)
plot(d$test, tb$punctual, type = "s", xlab = "x", ylab = "density")
lines(d$test, tb$tube[1, ], lty = 2, type = "s")
lines(d$test, tb$tube[2, ], lty = 2, type = "s")
lines(d$test, d$dobs, col = 2)
```

![](bagdenest_files/figure-html/tube-1.png)

## A small simulation study

The following mimics the comparison of the paper on a few models, with
very small `M` and `B` so that the vignette builds quickly. Increase
them to reproduce a real study. A seed is set for reproducibility.

``` r

simulate_errors <- function(models, n = 100, M = 3, B = 10) {
  res <- matrix(0, length(models), 3,
                dimnames = list(paste("model", models),
                                c("BagHist", "BagFP", "Bagkde")))
  for (i in seq_len(M)) {
    for (j in seq_along(models)) {
      dd  <- gendata(models[j], n)
      bfp <- BagHistfp(dd$train, dd$test, B)
      bk  <- Bagkde(dd$train, dd$test, B, bw = stats::bw.nrd0)
      res[j, ] <- res[j, ] + c(error(dd$dobs, bfp$bh)[1],
                               error(dd$dobs, bfp$bhfp)[1],
                               error(dd$dobs, bk)[1])
    }
  }
  signif(res / M, 3)
}

set.seed(1)
simulate_errors(c(1, 5, 13, 21))
#>          BagHist   BagFP  Bagkde
#> model 1   0.0140 0.00181 0.00294
#> model 5   0.0435 0.02630 0.02980
#> model 13  0.2970 0.06430 0.05140
#> model 21  0.0275 0.02070 0.04420
```

## Reference

Bourel, M. and Cugliari, J. (2019). Bagging of density estimators.
*Computational Statistics*, 34(4), 1849-1869.
[doi:10.1007/s00180-019-00889-9](https://doi.org/10.1007/s00180-019-00889-9)

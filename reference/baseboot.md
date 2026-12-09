# Variability band from bootstrap replicates

Computes a pointwise band around a density estimate from bootstrap
replicates: the lower and upper bounds are \`pointwise\` plus the
\`conf\` quantiles of the deviations (replicate - \`pointwise\`). It
describes the variability of the estimator; it is not a bias-corrected
confidence interval for the true density.

## Usage

``` r
baseboot(x, pointwise, bunch, conf = c(0.05, 0.95), plot = FALSE)
```

## Arguments

- x:

  evaluation points (only used for plotting).

- pointwise:

  numeric vector with the pointwise density estimate.

- bunch:

  matrix of bootstrap replicates of the estimate, one replicate per row
  and one evaluation point per column (at least 2 rows).

- conf:

  lower and upper quantile probabilities.

- plot:

  logical, draw the replicates and the band.

## Value

a 2-row matrix (\`Linf\`, \`Lsup\`) with the lower and upper bounds.

## References

Bourel, M. and Cugliari, J. (2019). Bagging of density estimators.
\*Computational Statistics\*, 34(4), 1849-1869.
[doi:10.1007/s00180-019-00889-9](https://doi.org/10.1007/s00180-019-00889-9)

## Examples

``` r
set.seed(1)
bunch <- matrix(rnorm(50 * 5, mean = 1), nrow = 50)
baseboot(1:5, rep(1, 5), bunch)
#>            [,1]       [,2]       [,3]       [,4]      [,5]
#> Linf -0.4285906 -0.2662607 -0.5937355 -0.4064641 -0.880039
#> Lsup  2.2534927  2.8032950  2.5697239  2.9825655  2.642845
```

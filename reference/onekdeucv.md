# Kernel density estimation with kernel density estimator on one sample

Gaussian kernel density estimate computed with \[ks::kde()\], with the
bandwidth selected by unbiased (least-squares) cross-validation by
default.

## Usage

``` r
onekdeucv(xx, grid, bw = bw.ucv)
```

## Arguments

- xx:

  numeric data vector (at least 2 finite values).

- grid:

  numeric vector of evaluation points.

- bw:

  bandwidth selector, a function taking the data and returning a single
  bandwidth. Defaults to \[stats::bw.ucv()\].

## Value

numeric vector with the density estimated over \`grid\`.

## References

Bourel, M. and Cugliari, J. (2019). Bagging of density estimators.
\*Computational Statistics\*, 34(4), 1849-1869.
[doi:10.1007/s00180-019-00889-9](https://doi.org/10.1007/s00180-019-00889-9)

## Examples

``` r
set.seed(1)
onekdeucv(rnorm(100), seq(-3, 3, length.out = 7))
#> [1] 0.001932668 0.045913802 0.196622226 0.401428079 0.279340353 0.062342478
#> [7] 0.005508139
```

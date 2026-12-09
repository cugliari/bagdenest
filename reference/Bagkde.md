# Density estimation with bagged kernel density estimators (Bagkde)

Builds kernel density estimators from bootstrap samples of the data and
averages the estimates.

## Usage

``` r
Bagkde(xx, grid, B = 10, bw = bw.ucv)
```

## Arguments

- xx:

  numeric vector (at least 2 finite values).

- grid:

  numeric vector of evaluation points.

- B:

  number of bootstrap samples (integer \>= 1).

- bw:

  bandwidth selector, a function returning a single bandwidth from a
  numeric vector. Defaults to \[stats::bw.ucv()\], which may warn that
  the minimum occurred at one end of the range on samples with ties.

## Value

numeric vector with the density estimated over \`grid\`.

## References

Bourel, M. and Cugliari, J. (2019). Bagging of density estimators.
\*Computational Statistics\*, 34(4), 1849-1869.
[doi:10.1007/s00180-019-00889-9](https://doi.org/10.1007/s00180-019-00889-9)

## See also

\[BagHist()\], \[BagHistfp()\]

## Examples

``` r
set.seed(1)
x <- rnorm(100)
Bagkde(x, seq(-3, 3, length.out = 7), B = 10, bw = stats::bw.nrd0)
#> [1] 0.0006113696 0.0348304596 0.2020261431 0.4014470468 0.2644205702
#> [6] 0.0548982584 0.0024515229
```

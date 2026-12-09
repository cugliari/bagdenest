# Density estimation with bagged frequency polygons (BagHistFP)

For each bootstrap sample of the data, a histogram and a frequency
polygon are computed, each with its own cross-validated number of bins
(\[bropt()\] and the frequency-polygon analogue). The estimates are
averaged over the bootstrap samples.

## Usage

``` r
BagHistfp(xx, grid, B = 10)
```

## Arguments

- xx:

  numeric vector (at least 2 finite values).

- grid:

  numeric vector of evaluation points.

- B:

  number of bootstrap samples (integer \>= 1).

## Value

A list with two numeric vectors evaluated over \`grid\`: \`bhfp\`, the
bagged frequency polygon, and \`bh\`, the bagged histogram.

## References

Bourel, M. and Cugliari, J. (2019). Bagging of density estimators.
\*Computational Statistics\*, 34(4), 1849-1869.
[doi:10.1007/s00180-019-00889-9](https://doi.org/10.1007/s00180-019-00889-9)

## See also

\[BagHist()\], \[Bagkde()\]

## Examples

``` r
set.seed(1)
x <- rnorm(100)
fit <- BagHistfp(x, seq(-6, 6, length.out = 100), B = 50)
str(fit)
#> List of 2
#>  $ bhfp: num [1:100] 0 0 0 0 0 0 0 0 0 0 ...
#>  $ bh  : num [1:100] 0 0 0 0 0 0 0 0 0 0 ...
```

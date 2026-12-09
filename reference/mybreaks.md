# Breaks for a density estimator

Equispaced breaks spanning the range of the data. If all observations
are equal, a unit-width interval centred on that value is used.

## Usage

``` r
mybreaks(x, nbr)
```

## Arguments

- x:

  numeric data vector.

- nbr:

  number of bins.

## Value

numeric vector of \`nbr + 1\` breaks.

## References

Bourel, M. and Cugliari, J. (2019). Bagging of density estimators.
\*Computational Statistics\*, 34(4), 1849-1869.
[doi:10.1007/s00180-019-00889-9](https://doi.org/10.1007/s00180-019-00889-9)

## Examples

``` r
mybreaks(c(0, 1), 4)
#> [1] 0.00 0.25 0.50 0.75 1.00
```

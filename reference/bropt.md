# Optimal number of histogram bins

Chooses the number of bins in \`2:(5 \* floor(sqrt(n)))\` minimising the
leave-one-out (cross-validation) risk estimate of the histogram.

## Usage

``` r
bropt(x)
```

## Arguments

- x:

  numeric vector of observations (at least 2, finite).

## Value

A list with element \`opt\`, the optimal number of bins.

## References

Wasserman, L. (2006). \*All of Nonparametric Statistics\*. Springer.
(Section 6.2, cross-validation for histograms.)

Bourel, M. and Cugliari, J. (2019). Bagging of density estimators.
\*Computational Statistics\*, 34(4), 1849-1869.
[doi:10.1007/s00180-019-00889-9](https://doi.org/10.1007/s00180-019-00889-9)

## Examples

``` r
set.seed(1)
bropt(rnorm(100))
#> $opt
#> [1] 3
#> 
```

# Prediction with a histogram

Evaluates the density of a histogram object on a set of points. Points
outside the histogram support get density 0. Bins are right-closed, as
in \[graphics::hist()\] (the first bin includes its lower bound).

## Usage

``` r
predict_hist(hh, x)
```

## Arguments

- hh:

  a histogram object, as returned by \[graphics::hist()\].

- x:

  numeric vector of evaluation points.

## Value

numeric vector of density values, same length as \`x\` (\`NA\` where
\`x\` is \`NA\`).

## References

Bourel, M. and Cugliari, J. (2019). Bagging of density estimators.
\*Computational Statistics\*, 34(4), 1849-1869.
[doi:10.1007/s00180-019-00889-9](https://doi.org/10.1007/s00180-019-00889-9)

## Examples

``` r
set.seed(1)
h <- hist(rnorm(100), plot = FALSE)
predict_hist(h, c(-1, 0, 1, 10))
#> [1] 0.14 0.42 0.38 0.00
```

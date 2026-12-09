# Estimation error criteria

Quadratic error (integrated squared error on the evaluation grid, taken
as a mean of squared differences) and log-likelihood of an estimate.

## Usage

``` r
error(obs, prev, digits = 3)
```

## Arguments

- obs:

  true density values on the evaluation points.

- prev:

  estimated density values on the same points.

- digits:

  number of significant digits of the result; \`NULL\` disables
  rounding.

## Value

numeric vector \`c(ise, loglik)\`. \`ise\` ignores \`NA\`s. \`loglik\`
is \`sum(log(prev))\` over non-missing values and is \`-Inf\` as soon as
one estimate is \`\<= 0\` (the estimator assigns zero density to a
point).

## References

Bourel, M. and Cugliari, J. (2019). Bagging of density estimators.
\*Computational Statistics\*, 34(4), 1849-1869.
[doi:10.1007/s00180-019-00889-9](https://doi.org/10.1007/s00180-019-00889-9)

## Examples

``` r
x <- seq(-3, 3, length.out = 50)
error(dnorm(x), dnorm(x, sd = 1.1))
#> [1]  2.98e-04 -1.15e+02
```

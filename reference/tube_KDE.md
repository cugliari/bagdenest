# Variability band with bagged kernel density estimators

At each of \`B\` steps a bootstrap sample of the training data is drawn,
a kernel density estimator is built and evaluated on the test grid. The
estimates are aggregated and a variability band is obtained with
\[baseboot()\].

## Usage

``` r
tube_KDE(data, B = 10, conf = c(0.05, 0.95), bw = bw.ucv)
```

## Arguments

- data:

  list with the training sample \`data\$train\` and the evaluation grid
  \`data\$test\` (sorted), e.g. as returned by \[gendata()\].

- B:

  number of bootstrap replications (integer \>= 2).

- conf:

  lower and upper quantile probabilities of the band.

- bw:

  bandwidth selector, see \[Bagkde()\].

## Value

A list with \`punctual\`, \`bunch\` and \`tube\`, see \[tube_hist()\].

## References

Bourel, M. and Cugliari, J. (2019). Bagging of density estimators.
\*Computational Statistics\*, 34(4), 1849-1869.
[doi:10.1007/s00180-019-00889-9](https://doi.org/10.1007/s00180-019-00889-9)

## Examples

``` r
set.seed(1)
d <- gendata(1, 100)
str(tube_KDE(d, B = 10, bw = stats::bw.nrd0))
#> List of 3
#>  $ punctual: num [1:100] 0.0384 0.0662 0.0699 0.0871 0.0903 ...
#>  $ bunch   : num [1:10, 1:100] 0.0156 0.0318 0.018 0.043 0.0834 ...
#>  $ tube    : num [1:2, 1:100] 0.0167 0.0765 0.0401 0.0952 0.0424 ...
#>   ..- attr(*, "dimnames")=List of 2
#>   .. ..$ : chr [1:2] "Linf" "Lsup"
#>   .. ..$ : NULL
```

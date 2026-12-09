# Variability band with bagged frequency polygons

At each of \`B\` steps a bootstrap sample of the training data is drawn,
a frequency polygon built on a histogram with \`nbr\` bins is evaluated
on the test grid (0 outside its support). The estimates are aggregated
and a variability band is obtained with \[baseboot()\].

## Usage

``` r
tube_fp(data, nbr = 50, B = 10, conf = c(0.05, 0.95))
```

## Arguments

- data:

  list with the training sample \`data\$train\` and the evaluation grid
  \`data\$test\` (sorted), e.g. as returned by \[gendata()\].

- nbr:

  number of bins of each histogram.

- B:

  number of bootstrap replications (integer \>= 2).

- conf:

  lower and upper quantile probabilities of the band.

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
str(tube_fp(d, B = 20))
#> List of 3
#>  $ punctual: num [1:100] 0.0389 0 0 0.103 0.1297 ...
#>  $ bunch   : num [1:20, 1:100] 0 0 0 0 0.0802 ...
#>  $ tube    : num [1:2, 1:100] 0 0.0832 0 0 0 ...
#>   ..- attr(*, "dimnames")=List of 2
#>   .. ..$ : chr [1:2] "Linf" "Lsup"
#>   .. ..$ : NULL
```

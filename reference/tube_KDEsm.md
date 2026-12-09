# Variability band with a smooth kernel density estimator

Fits a kernel density estimator with \[sm::sm.density()\] and returns
its variability band. The band level is fixed by \`sm\` (a band of two
standard errors around the estimate) and cannot be changed here.

## Usage

``` r
tube_KDEsm(data, bw = bw.ucv)
```

## Arguments

- data:

  list with the training sample \`data\$train\` and the evaluation grid
  \`data\$test\`, e.g. as returned by \[gendata()\].

- bw:

  bandwidth selector, see \[Bagkde()\].

## Value

A list with \`punctual\` (density estimate on \`data\$test\`) and
\`tube\` (2-row matrix with the lower and upper bounds).

## Details

Requires the suggested package sm.

## References

Bowman, A. W. and Azzalini, A. (1997). \*Applied Smoothing Techniques
for Data Analysis\*. Oxford University Press.

Bourel, M. and Cugliari, J. (2019). Bagging of density estimators.
\*Computational Statistics\*, 34(4), 1849-1869.
[doi:10.1007/s00180-019-00889-9](https://doi.org/10.1007/s00180-019-00889-9)

## Examples

``` r
if (requireNamespace("sm", quietly = TRUE)) {
  set.seed(1)
  d <- gendata(1, 100)
  str(tube_KDEsm(d, bw = stats::bw.nrd0))
}
#> List of 2
#>  $ punctual: num [1:100] 0.0511 0.0754 0.0784 0.0922 0.0948 ...
#>  $ tube    : num [1:2, 1:100] 0.0174 0.1027 0.0325 0.1361 0.0345 ...
```

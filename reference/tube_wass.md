# Confidence band with a histogram (Wasserman's construction)

Builds a histogram with \`nbr\` bins and a band on the square-root scale
of half-width \`cc = qnorm(1 - alpha / (2 m)) \* sqrt(m / n)\`, with
\`m\` the number of bins and \`n\` the sample size, evaluated on the
test grid.

## Usage

``` r
tube_wass(data, alpha = 0.1, nbr = 50, plot = FALSE, ...)
```

## Arguments

- data:

  list with the training sample \`data\$train\` and the evaluation grid
  \`data\$test\`, e.g. as returned by \[gendata()\].

- alpha:

  significance level (\`1 - alpha\` nominal coverage, Bonferroni
  corrected over the \`m\` bins).

- nbr:

  number of bins of the histogram.

- plot:

  logical, draw the histogram and the band.

- ...:

  further arguments passed to \[graphics::hist()\].

## Value

A list with \`punctual\` (histogram density on \`data\$test\`) and
\`tube\` (2-row matrix \`ln2\`, \`un2\` with the lower and upper
bounds).

## Details

The constant \`cc\` is implemented as in the original code of the
package. The band in Wasserman (2006, histogram confidence band on
\`\[0, 1\]\`) may use half of this value and assumes a support of length
one; the constant could not be verified against the source here, so
treat the coverage as approximate.

## References

Wasserman, L. (2006). \*All of Nonparametric Statistics\*. Springer.

Bourel, M. and Cugliari, J. (2019). Bagging of density estimators.
\*Computational Statistics\*, 34(4), 1849-1869.
[doi:10.1007/s00180-019-00889-9](https://doi.org/10.1007/s00180-019-00889-9)

## Examples

``` r
set.seed(1)
d <- gendata(1, 100)
str(tube_wass(d))
#> List of 2
#>  $ punctual: num [1:100] 0 0 0 0.108 0.108 ...
#>  $ tube    : num [1:2, 1:100] 0 4.77 0 4.77 0 ...
#>   ..- attr(*, "dimnames")=List of 2
#>   .. ..$ : chr [1:2] "ln2" "un2"
#>   .. ..$ : NULL
```

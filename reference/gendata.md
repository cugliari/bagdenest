# Simulated train/test data from reference densities

Draws a training sample and a test sample from one of 21 reference
densities, and returns the true density on the test points. The test
sample is sorted and restricted to \`(min(train), max(train)\]\`, so it
can contain fewer than \`n\` points.

## Usage

``` r
gendata(nummodel = 1, n = 100)
```

## Arguments

- nummodel:

  integer in 1:21 selecting the density:

  |     |                                                  |
  |-----|--------------------------------------------------|
  | 1   | standard normal                                  |
  | 2   | exponential(1)                                   |
  | 3   | chi-squared, 10 df                               |
  | 4   | Student t, 4 df                                  |
  | 5   | 0.5 N(-1, 0.3) + 0.5 N(1, 0.3)                   |
  | 6   | 0.25 N(-3, 0.5) + 0.5 N(0, 1) + 0.25 N(3, 0.5)   |
  | 7   | 0.55 N(-3, 0.5) + 0.35 N(0, 1) + 0.10 N(3, 0.5)  |
  | 8   | claw (benchden density 23)                       |
  | 9   | smooth comb (benchden density 24)                |
  | 10  | DENS2 (Rigollet): 0.5 N(0, 1) + 14 uniform bumps |
  | 11  | triangular on \[0, 2\], mode 1                   |
  | 12  | beta(2, 5)                                       |
  | 13  | uniform(0, 1)                                    |
  | 14  | kurtotic (nor1mix \`MW.nm4\`)                    |
  | 15  | asymmetric claw (\`MW.nm12\`)                    |
  | 16  | asymmetric double claw (\`MW.nm13\`)             |
  | 17  | smooth comb (\`MW.nm14\`)                        |
  | 18  | discrete comb (\`MW.nm15\`)                      |
  | 19  | distant bimodal (\`MW.nm16\`)                    |
  | 20  | DENS1 (Rigollet): 0.5 N(0, 1) + 10 uniform bumps |
  | 21  | 0.5 U(-2, -1) + 0.5 U(1, 2)                      |

- n:

  sample size.

## Value

A list with the training sample \`train\`, the sorted test sample
\`test\` and the true density values \`dobs\` at \`test\`.

## Details

Models 8 and 9 need the suggested package benchden; models 14 to 19 need
nor1mix. Mixture components receive exactly \`n \* weight\` points
(largest-remainder rounding), so the training sample always has \`n\`
points.

## References

Bourel, M. and Cugliari, J. (2019). Bagging of density estimators.
\*Computational Statistics\*, 34(4), 1849-1869.
[doi:10.1007/s00180-019-00889-9](https://doi.org/10.1007/s00180-019-00889-9)

Berlinet, A. and Devroye, L. (1994). A comparison of kernel density
estimates. \*Publications de l'Institut de Statistique de l'Universite
de Paris\*, 38(3), 3-59. (\`benchden\` densities.)

Marron, J. S. and Wand, M. P. (1992). Exact mean integrated squared
error. \*The Annals of Statistics\*, 20(2), 712-736. (\`nor1mix\`
densities.)

## Examples

``` r
set.seed(1)
d <- gendata(1, 100)
str(d)
#> List of 3
#>  $ train: num [1:100] -0.626 0.184 -0.836 1.595 0.33 ...
#>  $ test : num [1:100] -1.91 -1.66 -1.64 -1.54 -1.52 ...
#>  $ dobs : num [1:100] 0.0638 0.0998 0.1039 0.1225 0.126 ...
```

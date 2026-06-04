
<!-- README.md is generated from README.Rmd. Please edit that file -->

# bagdenest

------------------------------------------------------------------------

<!-- badges: start -->
<!-- badges: end -->

The goal of *bagdenest* is to provide density estimation by averaging
classical density estimators such as the histogram, the frequency
polygon and the kernel density estimators obtained over different
bootstrap samples of the original data.

------------------------------------------------------------------------

### License

This package is free and open source software, licensed under GPL-3.

------------------------------------------------------------------------

### Installation

- You can install (comming soon) the released version of bagdenest from
  [CRAN](https://CRAN.R-project.org) with:

``` r
install.packages("bagdenest")
```

- And the development version from [GitHub](https://github.com/) with:

``` r
# install.packages("devtools")
devtools::install_github("cugliari/bagdenest")
```

------------------------------------------------------------------------

### Example

This is a basic example which shows you how to display densities
estimator errors using *bagdenest*:

``` r
library(bagdenest)

simulations=function(n = 100, M = 10, B = 150){
  vec = c(1,3,5,7,8,11,10,13,17,19,20,21)
  AA = matrix(0, nrow = length(vec), ncol = 6)
  colnames(AA)=c("H","FP","Kde", "BagHist", "BagFP", "BagKde")
  rownames(AA)=c("normal","chi2_10","MIX_1","MIx_2","CLAW","Triangular",
                 "DENS2_rigollet","uniforme","SmooComb","DistBim","DENS1_rigollet","MIX_Unif")
  for(i in 1:M){
    A = matrix(NA, nrow = length(vec), ncol = 6)
    for(ll in 1:length(vec)){
      dd = gendata(vec[ll],n)
      bopt = bropt(dd$train)$opt  
      zz = hist(dd$train,breaks=mybreaks(dd$train,nbr=bopt),plot=F)
      bhist = BagHistfp(xx=dd$train, grid=dd$test, B)
      modelbagkde <- Bagkde(xx = dd$train, grid = dd$test, B)
      A[ll,]=c(error(dd$dobs,predict_hist(zz,dd$test))[1],
               error(dd$dobs,approxfun(x=zz$mids,y=zz$density)(dd$test))[1],
               error(dd$dobs,onekdeucv(dd$train,dd$test))[1],
               error(dd$dobs,bhist$bh)[1],
               error(dd$dobs,bhist$bhfp)[1],
               error(dd$dobs,modelbagkde)[1])
      }
    AA=AA+A
  }
  AA=AA/M
  print(AA)
}
simulations(n = 100, M = 2, B = 15)
#>                       H         FP         Kde   BagHist     BagFP    BagKde
#> normal         0.014325 0.00782000 0.007382500 0.0217500 6.250e-04 0.0207000
#> chi2_10        0.000405 0.00023875 0.000127615 0.0009005 8.245e-05 0.0005937
#> MIX_1          0.020975 0.00717500 0.002630000 0.0142500 1.236e-02 0.0082400
#> MIx_2          0.008445 0.00695000 0.002850000 0.0066950 7.620e-03 0.0053100
#> CLAW           0.023650 0.01955000 0.017700000 0.0259500 2.315e-02 0.0218000
#> Triangular     0.013950 0.00487000 0.004510000 0.0990000 6.790e-03 0.0613000
#> DENS2_rigollet 0.053550 0.05825000 0.063300000 0.0556500 6.545e-02 0.0525000
#> uniforme       0.006530 0.00376000 0.028500000 0.1945000 2.785e-02 0.0609000
#> SmooComb       0.014200 0.00828500 0.008005000 0.0160500 1.690e-02 0.0091900
#> DistBim        0.099450 0.06185000 0.028580000 0.0528500 3.860e-01 0.0263750
#> DENS1_rigollet 0.056350 0.05570000 0.056400000 0.0370500 5.715e-02 0.0435500
#> MIX_Unif       0.013850 0.01060000 0.010560000 0.0181500 2.390e-02 0.0124900
```

------------------------------------------------------------------------

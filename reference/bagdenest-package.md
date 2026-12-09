# bagdenest: Bagging of Density Estimators

Density estimation by averaging classical density estimators (histogram,
frequency polygon and kernel density estimator) computed over bootstrap
samples of the data, as proposed by Bourel and Cugliari (2019), together
with tools to build variability bands and to simulate test densities.

## Main functions

- \[BagHist()\], \[BagHistfp()\], \[Bagkde()\]: bagged estimators.

- \[tube_hist()\], \[tube_fp()\], \[tube_KDE()\], \[tube_KDEsm()\],
  \[tube_wass()\]: variability / confidence bands.

- \[gendata()\]: simulated train/test samples from 21 reference
  densities.

- \[error()\]: ISE and log-likelihood criteria.

## References

Bourel, M. and Cugliari, J. (2019). Bagging of density estimators.
\*Computational Statistics\*, 34(4), 1849-1869.
[doi:10.1007/s00180-019-00889-9](https://doi.org/10.1007/s00180-019-00889-9)

## See also

Useful links:

- <https://github.com/cugliari/bagdenest>

- Report bugs at <https://github.com/cugliari/bagdenest/issues>

## Author

**Maintainer**: Jairo Cugliari <Jairo.Cugliari@univ-lyon2.fr>
([ORCID](https://orcid.org/0000-0001-6779-0084)) \[copyright holder\]

Authors:

- Jairo Cugliari <Jairo.Cugliari@univ-lyon2.fr>
  ([ORCID](https://orcid.org/0000-0001-6779-0084)) \[copyright holder\]

- Mathias Bourel <mbourel@fing.edu.uy>
  ([ORCID](https://orcid.org/0000-0002-7472-7179)) \[copyright holder\]

- Youla Mohamed <m.youla@yahoo.fr> \[copyright holder\]

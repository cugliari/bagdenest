# Changelog

## bagdenest 0.1.0

First tracked release.

### Breaking changes

- [`Bagkde()`](https://cugliari.github.io/bagdenest/reference/Bagkde.md)
  no longer has the unused `dobs` argument; the signature is now
  `Bagkde(xx, grid, B = 10, bw = bw.ucv)`. Previously an unnamed third
  argument was silently taken as `dobs` instead of `B`.
- [`mybreaks()`](https://cugliari.github.io/bagdenest/reference/mybreaks.md)
  no longer has a default value for `x`.
- [`error()`](https://cugliari.github.io/bagdenest/reference/error.md)
  returns `-Inf` as log-likelihood when an estimate is `<= 0` (before,
  such points silently counted as 0) and gains a `digits` argument.
- [`predict_hist()`](https://cugliari.github.io/bagdenest/reference/predict_hist.md)
  follows the [`hist()`](https://rdrr.io/r/graphics/hist.html)
  convention of right-closed bins (a point lying exactly on an interior
  break was assigned to the bin on its right).
- [`gendata()`](https://cugliari.github.io/bagdenest/reference/gendata.md)
  allocates exactly `n * weight` points (largest-remainder rule) to each
  mixture component, so the training sample always has `n` points
  (before, non-integer counts were truncated, e.g. 92 points for model
  10). It fails with an informative error for `nummodel` outside 1:21.
- `benchden`, `nor1mix` and `sm` moved from `Imports` to `Suggests`; the
  functions using them check that they are installed.

### Bug fixes and robustness

- Input validation in
  [`BagHist()`](https://cugliari.github.io/bagdenest/reference/BagHist.md),
  [`BagHistfp()`](https://cugliari.github.io/bagdenest/reference/BagHistfp.md),
  [`Bagkde()`](https://cugliari.github.io/bagdenest/reference/Bagkde.md),
  [`bropt()`](https://cugliari.github.io/bagdenest/reference/bropt.md),
  [`mybreaks()`](https://cugliari.github.io/bagdenest/reference/mybreaks.md),
  [`baseboot()`](https://cugliari.github.io/bagdenest/reference/baseboot.md)
  and the `tube_*()` functions (`B >= 1`/`2`, finite samples of length
  \>= 2, constant samples).
- [`baseboot()`](https://cugliari.github.io/bagdenest/reference/baseboot.md)
  works with a single evaluation point.
- [`predict_hist()`](https://cugliari.github.io/bagdenest/reference/predict_hist.md)
  is vectorised
  ([`findInterval()`](https://rdrr.io/r/base/findInterval.html)),
  handles empty input and propagates `NA`.
- Loops use [`seq_len()`](https://rdrr.io/r/base/seq.html) instead of
  `1:B`.
- New `bw` argument to choose the bandwidth selector in
  [`Bagkde()`](https://cugliari.github.io/bagdenest/reference/Bagkde.md),
  [`onekdeucv()`](https://cugliari.github.io/bagdenest/reference/onekdeucv.md),
  [`tube_KDE()`](https://cugliari.github.io/bagdenest/reference/tube_KDE.md)
  and
  [`tube_KDEsm()`](https://cugliari.github.io/bagdenest/reference/tube_KDEsm.md).

### Other

- Removed `R/Annex_functions.R`: duplicated definitions of exported
  functions and unused research code (`boostkde`, `sintegral`,
  `cteboot`, `error_tube`, `ajustkde`, `onekdenrd*`, `onekdesj`, `ind`,
  `ind2`, `mel`, `melange`) are gone; they remain available in the git
  history.
- New tests (`testthat` 3e), vignette, `CITATION`, package-level help
  page, `@references` and examples for every exported function, GitHub
  Actions (R CMD check on several platforms, test coverage).

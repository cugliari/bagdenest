# bagdenest 0.1.0

First tracked release.

## Breaking changes

* `Bagkde()` no longer has the unused `dobs` argument; the signature is now
  `Bagkde(xx, grid, B = 10, bw = bw.ucv)`. Previously an unnamed third argument
  was silently taken as `dobs` instead of `B`.
* `mybreaks()` no longer has a default value for `x`.
* `error()` returns `-Inf` as log-likelihood when an estimate is `<= 0`
  (before, such points silently counted as 0) and gains a `digits` argument.
* `predict_hist()` follows the `hist()` convention of right-closed bins
  (a point lying exactly on an interior break was assigned to the bin on its
  right).
* `gendata()` allocates exactly `n * weight` points (largest-remainder rule) to
  each mixture component, so the training sample always has `n` points
  (before, non-integer counts were truncated, e.g. 92 points for model 10).
  It fails with an informative error for `nummodel` outside 1:21.
* `benchden`, `nor1mix` and `sm` moved from `Imports` to `Suggests`; the
  functions using them check that they are installed.

## Bug fixes and robustness

* Input validation in `BagHist()`, `BagHistfp()`, `Bagkde()`, `bropt()`,
  `mybreaks()`, `baseboot()` and the `tube_*()` functions (`B >= 1`/`2`,
  finite samples of length >= 2, constant samples).
* `baseboot()` works with a single evaluation point.
* `predict_hist()` is vectorised (`findInterval()`), handles empty input and
  propagates `NA`.
* Loops use `seq_len()` instead of `1:B`.
* New `bw` argument to choose the bandwidth selector in `Bagkde()`,
  `onekdeucv()`, `tube_KDE()` and `tube_KDEsm()`.

## Other

* Removed `R/Annex_functions.R`: duplicated definitions of exported functions
  and unused research code (`boostkde`, `sintegral`, `cteboot`, `error_tube`,
  `ajustkde`, `onekdenrd*`, `onekdesj`, `ind`, `ind2`, `mel`, `melange`) are
  gone; they remain available in the git history.
* New tests (`testthat` 3e), vignette, `CITATION`, package-level help page,
  `@references` and examples for every exported function, GitHub Actions
  (R CMD check on several platforms, test coverage).

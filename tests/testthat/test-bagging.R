integral <- function(grid, f) sum(f) * (grid[2] - grid[1])

test_that("bagged estimators integrate to ~1 and are reproducible", {
  set.seed(42)
  x <- rnorm(150)
  grid <- seq(-8, 8, length.out = 2001)

  bh <- BagHist(x, grid, B = 10)
  expect_equal(integral(grid, bh), 1, tolerance = 0.02)

  fp <- BagHistfp(x, grid, B = 10)
  expect_named(fp, c("bhfp", "bh"))
  expect_equal(integral(grid, fp$bhfp), 1, tolerance = 0.02)
  expect_equal(integral(grid, fp$bh), 1, tolerance = 0.02)

  kd <- Bagkde(x, grid, B = 5, bw = stats::bw.nrd0)
  expect_equal(integral(grid, kd), 1, tolerance = 0.02)

  set.seed(1); a <- BagHist(x, grid[1:10], B = 3)
  set.seed(1); b <- BagHist(x, grid[1:10], B = 3)
  expect_identical(a, b)
})

test_that("Bagkde takes B as third argument and rejects bad B", {
  set.seed(1)
  x <- rnorm(50)
  expect_false("dobs" %in% names(formals(Bagkde)))
  expect_equal(names(formals(Bagkde))[1:3], c("xx", "grid", "B"))
  expect_error(Bagkde(x, 0, B = 0), "`B`")
  expect_error(BagHist(x, 0, B = 1.5), "`B`")
  expect_error(BagHistfp(x, 0, B = -1), "`B`")
})

test_that("bagged estimators validate samples and propagate NA grid", {
  expect_error(BagHist(1, 0), "length >= 2")
  expect_error(BagHist(c(1, NA, 2), 0), "finite")
  set.seed(1)
  expect_equal(BagHist(rnorm(30), c(0, NA), B = 2)[2], NA_real_)
})

test_that("bagging works on tiny and constant samples", {
  set.seed(1)
  expect_length(BagHist(c(1, 2, 3), c(0, 2, 5), B = 3), 3)
  expect_length(BagHist(rep(1, 10), 1, B = 2), 1)
})

test_that("onekdeucv returns one density value per grid point", {
  set.seed(1)
  expect_length(onekdeucv(rnorm(50), seq(-1, 1, length.out = 5),
                          bw = stats::bw.nrd0), 5)
})

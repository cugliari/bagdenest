test_that("tube_* return consistent shapes", {
  set.seed(1)
  d <- gendata(1, 100)
  k <- length(d$test)

  for (f in list(tube_hist, tube_fp)) {
    r <- f(d, B = 8)
    expect_named(r, c("punctual", "bunch", "tube"))
    expect_equal(dim(r$bunch), c(8, k))
    expect_equal(dim(r$tube), c(2, k))
    expect_true(all(r$tube[1, ] <= r$tube[2, ] + 1e-12))
  }

  r <- tube_KDE(d, B = 4, bw = stats::bw.nrd0)
  expect_equal(dim(r$tube), c(2, k))

  w <- tube_wass(d)
  expect_length(w$punctual, k)
  expect_true(all(w$tube[1, ] <= w$punctual & w$punctual <= w$tube[2, ]))
})

test_that("tube_KDEsm works when sm is available", {
  skip_if_not_installed("sm")
  set.seed(1)
  d <- gendata(1, 100)
  r <- tube_KDEsm(d, bw = stats::bw.nrd0)
  expect_length(r$punctual, length(d$test))
  expect_equal(dim(r$tube), c(2, length(d$test)))
})

test_that("tube_* validate their input", {
  set.seed(1)
  d <- gendata(1, 50)
  expect_error(tube_hist(d, B = 1), "`B`")
  expect_error(tube_fp(list(train = 1:10), B = 3), "train.*test")
  expect_error(tube_KDE(1:10), "list")
})

models_core <- c(1:7, 10:13, 20, 21)

test_that("gendata returns train of size n and a consistent test sample", {
  set.seed(1)
  for (k in models_core) {
    d <- gendata(k, 101)
    expect_length(d$train, 101)
    expect_length(d$dobs, length(d$test))
    expect_false(is.unsorted(d$test))
    expect_true(all(d$test > min(d$train) & d$test <= max(d$train)))
    expect_true(all(is.finite(d$dobs) & d$dobs >= 0))
  }
})

test_that("gendata densities integrate to one", {
  set.seed(1)
  for (k in models_core) {
    m <- gendata_model(k)
    s <- m$r(20000)
    g <- seq(min(s) - 1, max(s) + 1, length.out = 20001)
    expect_equal(sum(m$d(g)) * (g[2] - g[1]), 1, tolerance = 0.01,
                 label = paste("model", k))
  }
})

test_that("gendata uses the stated distribution", {
  set.seed(2)
  d <- gendata(1, 5000)
  expect_equal(mean(d$train), 0, tolerance = 0.1)
  expect_equal(sd(d$train), 1, tolerance = 0.1)
  expect_equal(d$dobs, dnorm(d$test))
  set.seed(2)
  tr <- bagdenest:::rtriangle(5000, 0, 2, 1)
  expect_equal(mean(tr), 1, tolerance = 0.05)
  expect_equal(bagdenest:::dtriangle(c(-1, 1, 3), 0, 2, 1), c(0, 1, 0))
})

test_that("optional-package models work when available", {
  skip_if_not_installed("nor1mix")
  set.seed(1)
  d <- gendata(14, 100)
  expect_length(d$train, 100)
  skip_if_not_installed("benchden")
  expect_length(gendata(8, 100)$train, 100)
})

test_that("gendata validates nummodel and n", {
  expect_error(gendata(99, 10), "between 1 and 21")
  expect_error(gendata(0, 10), "between 1 and 21")
  expect_error(gendata(1, -1), "`n`")
})

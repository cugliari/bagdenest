test_that("predict_hist matches hist() bins and is 0 outside support", {
  h <- hist(c(1, 2, 2, 3, 3, 3, 4), breaks = 0:4, plot = FALSE)
  # right-closed bins (0,1], (1,2], (2,3], (3,4]
  expect_equal(predict_hist(h, c(0.5, 1, 2, 4)),
               h$density[c(1, 1, 2, 4)])
  expect_equal(predict_hist(h, c(-1, 5)), c(0, 0))
  expect_equal(predict_hist(h, numeric(0)), numeric(0))
  expect_equal(predict_hist(h, c(NA, 2.5)), c(NA, h$density[3]))
})

test_that("mybreaks spans the data and handles constant data", {
  expect_equal(mybreaks(c(0, 1), 4), c(0, 0.25, 0.5, 0.75, 1))
  expect_equal(mybreaks(c(2, 2), 2), c(1.5, 2, 2.5))
  expect_error(mybreaks(numeric(0), 3))
})

test_that("bropt validates input and returns a bin count", {
  set.seed(1)
  opt <- bropt(rnorm(100))$opt
  expect_gte(opt, 2)
  expect_lte(opt, 50)
  expect_error(bropt(1), "length >= 2")
  expect_error(bropt(c(1, NA, 3)), "finite")
  expect_silent(bropt(rep(2, 20)))
})

test_that("error() returns ISE and log-likelihood", {
  expect_equal(error(c(1, 2), c(1, 2), digits = NULL), c(0, log(2)))
  expect_equal(error(c(0, 0), c(1, 1), digits = NULL)[1], 1)
  expect_equal(error(c(1, 1), c(0.5, 0.5), digits = NULL)[2], 2 * log(0.5))
  expect_equal(error(c(1, 1), c(0, 0.5))[2], -Inf)
})

test_that("baseboot gives ordered bounds and validates input", {
  set.seed(1)
  bunch <- matrix(rnorm(200 * 4, mean = 2), ncol = 4)
  b <- baseboot(1:4, rep(2, 4), bunch)
  expect_equal(dim(b), c(2, 4))
  expect_true(all(b[1, ] <= b[2, ]))
  expect_error(baseboot(1:4, rep(2, 4), bunch[1, , drop = FALSE]),
               "at least 2")
  expect_error(baseboot(1:3, rep(2, 3), bunch), "one value per column")
  # single evaluation point
  expect_equal(dim(baseboot(1, 2, bunch[, 1, drop = FALSE])), c(2, 1))
})

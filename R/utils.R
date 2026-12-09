# Internal helpers: input checks, histogram risks, plotting, triangular law.

check_sample <- function(x, name = "xx", min_n = 2L) {
  if (!is.numeric(x) || length(x) < min_n || !all(is.finite(x))) {
    stop("`", name, "` must be a finite numeric vector of length >= ", min_n,
         call. = FALSE)
  }
  invisible(x)
}

check_B <- function(B, min_B = 1L) {
  ok <- is.numeric(B) && length(B) == 1L && isTRUE(B >= min_B) &&
    isTRUE(B == floor(B))
  if (!ok) {
    stop("`B` must be a single integer >= ", min_B, call. = FALSE)
  }
  invisible(B)
}

check_data <- function(data) {
  if (!is.list(data) || is.null(data$train) || is.null(data$test)) {
    stop("`data` must be a list with elements `train` and `test`",
         call. = FALSE)
  }
  check_sample(data$train, "data$train")
  if (!is.numeric(data$test)) {
    stop("`data$test` must be numeric", call. = FALSE)
  }
  invisible(data)
}

need_pkg <- function(pkg, why) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("Package '", pkg, "' is required ", why,
         ". Please install it with install.packages(\"", pkg, "\").",
         call. = FALSE)
  }
  invisible(TRUE)
}

# Leave-one-out risk estimate of a histogram with m bins on `xlim`.
riskhist <- function(obs, m, xlim = c(0, 1)) {
  obs01  <- (obs - xlim[1]) / (xlim[2] - xlim[1])
  h      <- 1 / m
  n      <- length(obs)
  breaks <- seq(0, 1, length.out = m + 1)
  p_hat  <- hist(obs01, plot = FALSE, breaks = breaks,
                 warn.unused = FALSE)$counts / n

  2 / h / (n - 1) - (n + 1) / (n - 1) / h * sum(p_hat^2)
}

# Risk estimate of a frequency polygon with m bins on `xlim`.
riskfp <- function(obs, m, xlim = c(0, 1)) {
  obs01  <- (obs - xlim[1]) / (xlim[2] - xlim[1])
  h      <- 1 / m
  n      <- length(obs)
  breaks <- seq(0, 1, length.out = m + 1)
  p_hat  <- hist(obs01, plot = FALSE, breaks = breaks,
                 warn.unused = FALSE)$counts

  vs <- cbind(c(0, 0, p_hat), c(0, -2 * p_hat, 0), c(p_hat, 0, 0))

  271 / (480 * n * h) + 49 / (2880 * n^2 * h) * sum(rowSums(vs)^2)
}

# Number of bins minimising `riskfp` (at least 5).
broptfp <- function(x) {
  check_sample(x, "x")
  Mgrid <- 2:max(2L, 5 * floor(sqrt(length(x))))
  J     <- numeric(length(Mgrid))
  for (m in seq_along(Mgrid)) {
    J[m] <- riskfp(obs = x, Mgrid[m], xlim = c(min(x) - 0.5, max(x) + 0.5))
  }
  list(opt = max(5, Mgrid[which.min(J)]))
}

plotbunch <- function(x, punctual, bunch, inf, sup) {
  matplot(x, bunch, type = "l", col = "grey", lty = 1, lwd = 2, ylab = "")
  lines(x, punctual, lwd = 2)
  lines(x, inf, lwd = 2, lty = 2)
  lines(x, sup, lwd = 2, lty = 2)
}

# Triangular distribution on [a, b] with mode c (inverse-cdf sampling).
rtriangle <- function(n, a = 0, b = 1, c = 0.5) {
  u  <- runif(n)
  fc <- (c - a) / (b - a)
  ifelse(u < fc,
         a + sqrt(u * (b - a) * (c - a)),
         b - sqrt((1 - u) * (b - a) * (b - c)))
}

dtriangle <- function(x, a = 0, b = 1, c = 0.5) {
  d <- numeric(length(x))
  left  <- x >= a & x < c
  right <- x > c & x <= b
  d[left]  <- 2 * (x[left] - a) / ((b - a) * (c - a))
  d[x == c] <- 2 / (b - a)
  d[right] <- 2 * (b - x[right]) / ((b - a) * (b - c))
  d
}

# Sample n points from a finite mixture. Component sizes are allocated with the
# largest-remainder rule so that exactly n points are returned.
rmixture <- function(n, w, samplers) {
  w     <- w / sum(w)
  size  <- floor(n * w)
  extra <- n - sum(size)
  if (extra > 0) {
    top <- order(n * w - size, decreasing = TRUE)[seq_len(extra)]
    size[top] <- size[top] + 1L
  }
  unlist(Map(function(k, s) if (k > 0) s(k) else numeric(0), size, samplers))
}

dmixture <- function(x, w, densities) {
  w <- w / sum(w)
  Reduce(`+`, Map(function(wk, d) wk * d(x), w, densities))
}

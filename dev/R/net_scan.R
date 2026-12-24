# Fisher's exact test for an m x 2 table: tree_scan plus merging.
#
# All partial tables of a row are held at once. Those with the same
# remaining problem and the same product, to 1e-12, are merged into one
# with a weight, so far fewer are extended on larger tables.
#
# Limit: the products of probabilities underflow when that of the
# observed table is below about 1e-308. This happens on tables with
# several hundred rows, and the result is then wrong without a warning.
# exact_test() checks for this.
#
# x: matrix of counts with two columns. Returns the two-sided p-value.
# src/rx2_net_sweep.cpp uses the same idea in C++, and
# dev/python/net_scan.py is a version in integer arithmetic.

net_scan <- function(x) {
  r <- rowSums(x); m <- nrow(x); a1 <- sum(x[, 1]); p <- a1 / sum(r)
  left <- c(rev(cumsum(rev(r))), 0)
  g <- lapply(r, function(n) dbinom(0:n, n, p))
  t <- prod(dbinom(x[, 1], r, p)) * (1 + 3.45254e-7)
  hi <- lo <- matrix(1, m + 1, a1 + 1)
  for (k in m:1) for (a in 0:min(a1, left[k])) {
    y <- max(0, a - left[k + 1]):min(r[k], a)
    hi[k, a + 1] <- max(g[[k]][y + 1] * hi[k + 1, a - y + 1])
    lo[k, a + 1] <- min(g[[k]][y + 1] * lo[k + 1, a - y + 1])
  }
  a <- a1; q <- w <- 1; s <- 0
  for (k in 1:m) {
    b <- rep(a, each = r[k] + 1) - 0:r[k]
    v <- rep(q, each = r[k] + 1) * g[[k]]; w <- rep(w, each = r[k] + 1)
    ok <- b >= 0 & b <= left[k + 1]; b <- b[ok]; v <- v[ok]; w <- w[ok]
    add <- v * hi[k + 1, b + 1] <= t
    s <- s + sum((w * v * dbinom(b, left[k + 1], p))[add])
    go <- which(!add & v * lo[k + 1, b + 1] <= t)
    if (!length(go)) break
    go <- go[order(b[go], v[go])]; b <- b[go]; v <- v[go]; w <- w[go]
    new <- c(TRUE, diff(b) > 0 | diff(v) > 1e-12 * v[-1])
    w <- rowsum(w * v, cumsum(new))[, 1] / v[new]; a <- b[new]; q <- v[new]
  }
  s / dbinom(a1, sum(r), p)
}

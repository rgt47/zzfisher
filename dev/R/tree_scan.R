# Fisher's exact test for an m x 2 table by a tree search.
#
# Rows are placed one at a time, following one partial table at a time.
# hi and lo hold the largest and smallest product over the completions
# of every partial table. A partial table is added with all its
# completions, dropped, or followed further.
#
# Limit: the products of probabilities underflow when that of the
# observed table is below about 1e-308. This happens on tables with
# several hundred rows, and the result is then wrong without a warning.
# exact_test() checks for this.
#
# x: matrix of counts with two columns. Returns the two-sided p-value.
# The C++ version is src/rx2_tree_scan.cpp.

tree_scan <- function(x) {
  r <- rowSums(x); m <- nrow(x); a1 <- sum(x[, 1]); p <- a1 / sum(r)
  left <- c(rev(cumsum(rev(r))), 0)
  g <- lapply(r, function(n) dbinom(0:n, n, p))
  t <- prod(dbinom(x[, 1], r, p)) * (1 + 3.45254e-7)
  hi <- lo <- matrix(1, m + 1, a1 + 1)
  child <- function(k, a) max(0, a - left[k + 1]):min(r[k], a)
  for (k in m:1) for (a in 0:min(a1, left[k])) {
    y <- child(k, a)
    hi[k, a + 1] <- max(g[[k]][y + 1] * hi[k + 1, a - y + 1])
    lo[k, a + 1] <- min(g[[k]][y + 1] * lo[k + 1, a - y + 1])
  }
  walk <- function(k, a, q) {
    y <- child(k, a); v <- q * g[[k]][y + 1]; b <- a - y
    add <- v * hi[k + 1, b + 1] <= t
    go <- which(!add & v * lo[k + 1, b + 1] <= t)
    sum((v * dbinom(b, left[k + 1], p))[add]) +
      sum(vapply(go, function(i) walk(k + 1, b[i], v[i]), 0))
  }
  walk(1, a1, 1) / dbinom(a1, sum(r), p)
}

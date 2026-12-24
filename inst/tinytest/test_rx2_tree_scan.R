library(tinytest)

# Tests for the short m x 2 tree kernel (src/rx2_tree_scan.cpp).
# References: complete enumeration, fisher.test, and the network
# kernel for m x 2 tables, which shares no code with it.

ns <- environment(net_tree_cpp)
scan_p <- get('.rx2_tree_scan_cpp', envir = ns)
sweep_p <- get('.rx2_net_sweep_cpp', envir = ns)
two <- function(y, r) {
  x <- cbind(y, r - y, deparse.level = 0)
  storage.mode(x) <- 'integer'
  x
}
rel <- function(a, b) abs(a - b) / b

enum_p <- function(x) {
  r <- rowSums(x)
  g <- as.matrix(expand.grid(lapply(r, function(k) 0:k)))
  g <- g[rowSums(g) == sum(x[, 1]), , drop = FALSE]
  w <- apply(g, 1, function(y) prod(choose(r, y)))
  obs <- prod(choose(r, x[, 1]))
  sum(w[w <= obs * (1 + 3.45254e-7)]) / choose(sum(r), sum(x[, 1]))
}

set.seed(20261224)
for (i in 1:60) {
  m <- sample(2:5, 1)
  r <- sample(1:6, m, replace = TRUE)
  x <- two(rbinom(m, r, 0.4), r)
  expect_true(rel(scan_p(x), enum_p(x)) < 1e-12,
    info = paste('enumeration, table', i))
  expect_equal(scan_p(x[, 2:1]), scan_p(x), tolerance = 1e-12,
    info = 'swapping the columns changes nothing')
  expect_equal(scan_p(x[m:1, ]), scan_p(x), tolerance = 1e-12,
    info = 'reversing the rows changes nothing')
}

# Large rows with few outcomes. Factors scaled to choose(r, r / 2)
# underflow here, and an early draft returned 1 for the first table.
for (x in list(two(c(5, 0, 0), c(600, 600, 600)),
               two(c(1, 3, 2), c(2000, 3000, 2500)),
               two(c(260, 240, 250), c(510, 470, 520)))) {
  expect_true(rel(scan_p(x), fisher.test(x)$p.value) < 1e-8,
    info = paste('large rows:', paste(x[, 1], collapse = ' ')))
}

# A small p-value keeps its relative accuracy.
x <- two(c(40, 1, 0), c(40, 41, 42))
expect_true(scan_p(x) < 1e-20)
expect_true(rel(scan_p(x), sweep_p(x)) < 1e-10, info = 'small p')

# Many rows. With rows of 3 every product is a power of 3, so the
# exact p-value follows from counting tables by that power. Adding
# all terms into one running total was off by 3e-10 at 18 rows.
x <- two(rep(c(2, 0, 1), 6), rep(3, 18))
ways <- matrix(0, 55, 19)
ways[1, 1] <- 1
for (i in 1:18) {
  nxt <- 0 * ways
  for (y in 0:3) {
    s <- as.integer(y %in% 1:2)
    ii <- seq_len(55 - y)
    jj <- seq_len(19 - s)
    nxt[ii + y, jj + s] <- nxt[ii + y, jj + s] + 3^s * ways[ii, jj]
  }
  ways <- nxt
}
expect_true(rel(scan_p(x), sum(ways[19, 1:13]) / choose(54, 18)) < 1e-13,
  info = '18 rows against an exact count')

# No limit of 20 rows; empty rows and an empty column are allowed.
x <- two(rep(c(1, 0, 0, 0, 0, 0), 4), rep(1:3, 8))
expect_true(rel(scan_p(x), sweep_p(x)) < 1e-12, info = '24 rows')
x <- two(c(3, 0, 1), c(5, 0, 6))
expect_true(rel(scan_p(x), enum_p(x)) < 1e-12, info = 'empty row')
expect_identical(scan_p(two(c(0, 0, 0), c(3, 4, 5))), 1)
expect_error(scan_p(matrix(1:6, 2)), '2 columns')

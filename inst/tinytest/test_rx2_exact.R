library(tinytest)

# The two m x 2 kernels that use no logarithms, against p-values
# computed in integer arithmetic (tools/make-exact-rx2.py). The tables
# include large rows, up to 24 rows, and very small p-values.

ns <- environment(net_tree_cpp)
kernels <- list(net_sweep = get('.rx2_net_sweep_cpp', envir = ns),
                tree_scan = get('.rx2_tree_scan_cpp', envir = ns))
d <- read.table('exact_rx2.txt', colClasses = 'character',
  col.names = c('type', 'p', 'y', 'r'))
ints <- function(s) as.integer(strsplit(s, ',', fixed = TRUE)[[1]])
p <- as.numeric(d$p)
for (k in names(kernels)) {
  got <- vapply(seq_len(nrow(d)), function(i) {
    y <- ints(d$y[i])
    kernels[[k]](cbind(y, ints(d$r[i]) - y, deparse.level = 0))
  }, 0)
  # Below about 1e-300 a double cannot hold full precision.
  use <- p > 1e-290
  expect_true(all(is.finite(got)), info = paste(k, 'returns numbers'))
  expect_true(all(got[!use] < 1e-289), info = paste(k, 'underflow'))
  for (type in unique(d$type)) {
    i <- use & d$type == type
    expect_true(max(abs(got[i] - p[i]) / p[i]) < 1e-13,
      info = paste(k, 'on tables of type', type))
  }
}

# The network kernel against its earlier version, which uses
# logarithms, on tables with many tied products and on untied ones.
old <- get('.rx2_net_sweep_log_cpp', envir = ns)
set.seed(20261225)
for (i in 1:40) {
  m <- sample(6:12, 1)
  r <- if (i %% 2) rep(sample(2:6, 1), m) else sample(1:8, m, TRUE)
  y <- rbinom(m, r, 0.4)
  x <- cbind(y, r - y, deparse.level = 0)
  a <- kernels$net_sweep(x)
  expect_true(abs(a - old(x)) / a < 1e-11,
    info = paste('agrees with the earlier version, table', i))
  expect_equal(kernels$net_sweep(x[m:1, 2:1]), a, tolerance = 1e-13,
    info = 'order of rows and columns changes nothing')
}

# Long tables of rows with total 2. The p-value has a closed sum over
# the number of rows (1, 1), which is the only thing that varies.
long_table <- function(a, b, o) {
  matrix(rep(c(2L, 0L, 1L, 0L, 2L, 1L), rep(c(a, b, o), 2)), ncol = 2)
}
long_p <- function(a, b, o) {
  n1 <- seq(o %% 2, 2 * min(a, b) + o, 2)
  n2 <- (2 * a + o - n1) / 2
  n0 <- a + b + o - n1 - n2
  lw <- n1 * log(2) - lgamma(n1 + 1) - lgamma(n2 + 1) - lgamma(n0 + 1)
  w <- exp(lw - max(lw))
  sum(w[n1 <= o]) / sum(w)
}
for (z in list(c(185, 185, 290), c(195, 195, 310), c(220, 220, 360),
               c(200, 150, 400), c(180, 200, 420))) {
  want <- do.call(long_p, as.list(z))
  got <- kernels$net_sweep(do.call(long_table, as.list(z)))
  expect_true(abs(got / want - 1) < 1e-9,
    info = paste('long table with', sum(z), 'rows'))
}
expect_error(kernels$net_sweep(long_table(520, 520, 60)), 'out of range',
  info = 'products would underflow: an error, not a wrong p-value')
expect_identical(kernels$net_sweep(cbind(c(600L, 0L), c(0L, 600L))), 0,
  info = 'p-value below the smallest double')
for (k in names(kernels)) {
  expect_error(kernels[[k]](cbind(c(1000000L, 1100000000L, 5L),
    c(1000000L, 5L, 1100000000L))), 'total too large',
    info = paste(k, 'refuses a total above the integer limit'))
  expect_error(kernels[[k]](cbind(c(NA, 1L), c(2L, 3L))), 'NA')
}

# Exact p-values (dev/python/net_scan.py) of tables with large rows.
# On the first two, products far from the center round to zero, and a
# search for the largest completion that starts from the previous one
# gets lost there and gives 1. The others have one large row and very
# small ones, where only a few counts of the large row can occur.
large_rows <- list(
  list(c(615, 704, 628),
    c(1699, 1917, 1749), 0.8726524541337802),
  list(c(501, 585, 404, 411),
    c(1081, 1311, 882, 910), 0.8528534264392222),
  list(c(301, 0, 3),
    c(782, 2, 7), 0.7337017537400441),
  list(c(233, 4, 0),
    c(701, 14, 1), 1.0),
  list(c(159, 1, 1),
    c(926, 2, 3), 0.2080937326414803),
  list(c(1, 79, 0, 21),
    c(3, 2000, 4, 218), 0.0007508252953493242)
)
for (z in large_rows) {
  got <- kernels$net_sweep(cbind(z[[1]], z[[2]] - z[[1]]))
  expect_true(abs(got / z[[3]] - 1) < 1e-13,
    info = paste('large rows:', paste(z[[2]], collapse = ', ')))
}

# Rows from 1 to several hundred in one table, against tree_scan.
set.seed(20261224)
for (i in 1:60) {
  m <- sample(3:5, 1)
  r <- round(exp(runif(m, 0, log(c(900, 250, 60)[m - 2]))))
  y <- rbinom(m, r, runif(1, 0.05, 0.5))
  x <- cbind(y, r - y, deparse.level = 0)
  storage.mode(x) <- 'integer'
  a <- kernels$net_sweep(x)
  expect_true(abs(a / kernels$tree_scan(x) - 1) < 1e-11,
    info = paste('uneven rows, table', i))
}

# A table that would run for minutes must stop when asked. Rcpp turns
# the time limit into an interrupt.
r <- c(400L, 310L, 520L, 280L, 450L, 390L, 350L, 470L, 430L)
y <- c(171L, 110L, 219L, 104L, 188L, 143L, 151L, 180L, 183L)
hard <- cbind(y, r - y, deparse.level = 0)
stopped <- tryCatch({
  setTimeLimit(elapsed = 0.5, transient = TRUE)
  kernels$net_sweep(hard)
  'finished'
}, interrupt = function(e) 'stopped', error = function(e) 'stopped')
setTimeLimit()
expect_identical(stopped, 'stopped', info = 'net_sweep can be interrupted')

expect_error(kernels$net_sweep(matrix(1:6, 2)), '2 columns')
expect_error(kernels$net_sweep(matrix(c(-1L, 2L, 3L, 4L), 2)),
  'non-negative')
expect_identical(kernels$net_sweep(matrix(c(0L, 0L, 3L, 4L), 2)), 1)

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

# benchmark_rxc_bounds.R
#
# Times the r x c kernel on a fixed seeded table set and checks it
# against fisher.test(). Run before and after a bounds change to
# quantify the improvement: the seed fixes the tables, so timings
# are comparable across kernel versions.
#
# Usage: Rscript analysis/scripts/benchmark_rxc_bounds.R

suppressMessages(pkgload::load_all(quiet = TRUE))
suppressMessages(library(microbenchmark))
set.seed(20260806)

rand_rxc <- function(m, c, rho) {
  y <- matrix(0L, m, c)
  for (i in 1:m) {
    draw <- sample.int(c, rho, replace = TRUE)
    for (j in 1:c) y[i, j] <- sum(draw == j)
  }
  y
}

cells <- list(c(3, 3, 6), c(4, 3, 5), c(5, 3, 4),
              c(4, 4, 4), c(3, 4, 6), c(5, 4, 3))
total_us <- 0
for (cell in cells) {
  m <- cell[1]; cc <- cell[2]; rho <- cell[3]
  ts <- c()
  for (rep in 1:6) {
    dat <- rand_rxc(m, cc, rho)
    if (any(colSums(dat) == 0)) next
    ref <- fisher.test(dat, workspace = 2e7)$p.value
    got <- .rxc_tree_memo_cpp(dat)
    stopifnot(abs(got - ref) < 1e-11)
    ts <- c(ts, median(microbenchmark(
      .rxc_tree_memo_cpp(dat), times = 5L)$time) / 1e3)
  }
  cat(sprintf("m=%d c=%d rho=%d  median %9.1f us  (n=%d)\n",
              m, cc, rho, median(ts), length(ts)))
  total_us <- total_us + median(ts)
}
cat(sprintf("\nsum of cell medians: %.1f us\n", total_us))

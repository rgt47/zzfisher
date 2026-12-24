# Which kernel should exact_test() run on a two-column table?
# Times net_tree against net_sweep on random tables by number of rows
# and mean row total. The rule in .auto_method() comes from this grid.
# Usage: Rscript dev/scripts/benchmark_auto_method.R
suppressMessages({
  library(zzfisher)
  library(microbenchmark)
})
set.seed(8)
net_tree <- utils::getFromNamespace('.net_tree', 'zzfisher')
net_sweep <- utils::getFromNamespace('.rx2_net_sweep_cpp', 'zzfisher')

random_table <- function(m, mean_row) {
  r <- round(mean_row * runif(m, 0.6, 1.4))
  y <- rbinom(m, r, runif(1, 0.15, 0.5))
  y[1] <- max(y[1], 1)
  x <- cbind(y, r - y)
  storage.mode(x) <- 'integer'
  x
}

time_ratio <- function(x) {
  s <- summary(microbenchmark(net_tree(x), net_sweep(x), times = 25))
  s$median[1] / s$median[2]
}

for (m in 2:6) {
  for (mean_row in c(8, 25, 60, 100, 200, 400)) {
    if (m == 6 && mean_row > 100) next
    ratio <- replicate(7, time_ratio(random_table(m, mean_row)))
    cat(sprintf('%d rows, mean row total %3d: net_tree / net_sweep %.2f\n',
                m, mean_row, median(ratio)))
  }
}

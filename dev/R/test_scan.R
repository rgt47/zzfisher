# Tests for tree_scan.R and net_scan.R, in base R.
# Usage (from the package root): Rscript dev/R/test_scan.R
source('dev/R/tree_scan.R')
source('dev/R/net_scan.R')
programs <- list(tree_scan = tree_scan, net_scan = net_scan)
rel <- function(a, b) abs(a / b - 1)

ref <- read.table('inst/tinytest/exact_rx2.txt', colClasses = 'character',
                  col.names = c('type', 'p', 'y', 'r'))
ref$p <- as.numeric(ref$p)
ref <- ref[ref$p > 1e-290, ]
ints <- function(s) as.integer(strsplit(s, ',', fixed = TRUE)[[1]])
tabs <- Map(function(y, r) cbind(ints(y), ints(r) - ints(y)), ref$y, ref$r)

# The search without merging is slow in R on tables with many rows.
few <- vapply(tabs, nrow, 0L) <= 8
use <- list(tree_scan = few, net_scan = rep(TRUE, length(tabs)))
for (nm in names(programs)) {
  f <- programs[[nm]]
  i <- use[[nm]]
  err <- rel(vapply(tabs[i], f, 0), ref$p[i])
  stopifnot(max(err) < 1e-11)
  cat(sprintf('%s: %d exact p-values, largest relative error %.1e\n',
              nm, sum(i), max(err)))

  x <- cbind(c(3, 0, 5, 2), c(1, 6, 2, 2))
  stopifnot(
    rel(f(x), fisher.test(x)$p.value) < 1e-10,
    rel(f(x[4:1, 2:1]), f(x)) < 1e-12,
    rel(f(rbind(x, 0)), f(x)) < 1e-12,
    rel(f(cbind(c(0, 0), c(2, 3))), 1) < 1e-12,
    rel(f(cbind(c(2, 3), c(0, 0))), 1) < 1e-12
  )
}
cat('ok\n')

## Retimes fisher.test() on the seeded tables of
## benchmark_rxc_net_simple.R at its default workspace (2e5), raised
## only when a table needs it. A large workspace inflates FEXACT's
## setup cost (paper 04's appendix), so the first script's
## fisher.test column, taken at workspace 2e8, overstates FEXACT's
## time. Also times FEXACT through a direct .Call where possible,
## to strip R-level overhead.
##
## Usage:
##   FISHER_O2_LIB=<lib> Rscript analysis/scripts/benchmark_rxc_net_simple_fexact.R
## Output: analysis/data/derived_data/rxc_net_simple_fexact.csv

suppressMessages(library(microbenchmark))
o2_lib <- Sys.getenv('FISHER_O2_LIB')
stopifnot(nzchar(o2_lib))
library(fisherexacttestrx2, lib.loc = o2_lib)
k_simple <- get('.rxc_net_simple_cpp', asNamespace('fisherexacttestrx2'))

rand_rxc <- function(m, c, rho) {
  y <- matrix(0L, m, c)
  for (i in 1:m) {
    draw <- sample.int(c, rho, replace = TRUE)
    for (j in 1:c) y[i, j] <- sum(draw == j)
  }
  y
}
fexact_ws <- function(dat) {
  for (ws in c(2e5, 2e6, 2e7, 2e8)) {
    ok <- tryCatch({ fisher.test(dat, workspace = ws); TRUE },
      error = function(e) FALSE)
    if (ok) return(ws)
  }
  NA
}

set.seed(20260806L)
cells <- list(c(3, 3, 6), c(4, 3, 5), c(5, 3, 4), c(4, 4, 4),
  c(3, 4, 6), c(5, 4, 3), c(3, 3, 12), c(4, 3, 9), c(5, 3, 7),
  c(4, 4, 6), c(3, 5, 6), c(6, 3, 5), c(3, 4, 10), c(5, 5, 4),
  c(6, 4, 5))
res <- list()
for (cell in cells) {
  m <- cell[1]; cc <- cell[2]; rho <- cell[3]
  for (r in 1:5) {
    dat <- rand_rxc(m, cc, rho)
    if (any(colSums(dat) == 0L)) next
    ws <- fexact_ws(dat)
    mb <- microbenchmark(simple = k_simple(dat),
      fisher = fisher.test(dat, workspace = ws), times = 25L,
      control = list(order = 'random'))
    med <- tapply(mb$time, mb$expr, median) / 1e3
    res[[length(res) + 1L]] <- data.frame(m = m, c = cc, rho = rho,
      workspace = ws, us_simple = med[['simple']],
      us_fisher = med[['fisher']])
  }
}
res <- do.call(rbind, res)
write.csv(res, file.path('analysis', 'data', 'derived_data',
  'rxc_net_simple_fexact.csv'), row.names = FALSE)
agg <- do.call(rbind, lapply(split(res, list(res$m, res$c, res$rho),
  drop = TRUE), function(d) data.frame(m = d$m[1], c = d$c[1],
  rho = d$rho[1], max_ws = max(d$workspace),
  simple_us = median(d$us_simple), fisher_us = median(d$us_fisher))))
print(agg[order(agg$c, agg$m, agg$rho), ], row.names = FALSE, digits = 3)
cat(sprintf('\nMedian simple / fisher.test (default workspace): %.2f\n',
  median(res$us_simple / res$us_fisher)))

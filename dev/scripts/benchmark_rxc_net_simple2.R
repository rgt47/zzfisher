## A/B of the two readable network kernels (.rxc_net_simple_cpp and
## .rxc_net_simple2_cpp) against .rxc_net_sweep_cpp and fisher.test()
## at its default workspace (raised only when a table needs it).
##
## Usage:
##   FISHER_O2_LIB=<lib> Rscript analysis/scripts/benchmark_rxc_net_simple2.R
## Output: analysis/data/derived_data/rxc_net_simple2_timing.csv

suppressMessages(library(microbenchmark))
o2_lib <- Sys.getenv('FISHER_O2_LIB')
stopifnot(nzchar(o2_lib))
library(fisherexacttestrx2, lib.loc = o2_lib)
ns <- asNamespace('fisherexacttestrx2')
k1 <- get('.rxc_net_simple_cpp', ns)
k2 <- get('.rxc_net_simple2_cpp', ns)
ksw <- get('.rxc_net_sweep_cpp', ns)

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

## Correctness of version 2.
set.seed(20260807L)
d <- c()
for (m in 2:5) for (cc in 2:5) for (rho in c(2, 4, 6)) for (r in 1:5) {
  dat <- rand_rxc(m, cc, rho)
  if (sum(dat) < 2L) next
  ref <- fisher.test(dat, workspace = 2e8)$p.value
  d <- c(d, abs(k2(dat) - ref), abs(k2(dat) - k1(dat)))
}
for (k in c(8L, 16L, 20L)) {
  dat <- diag(k, 3); storage.mode(dat) <- 'integer'
  d <- c(d, abs(k2(dat) - k1(dat)) / k1(dat))
}
cat(sprintf('Version 2: max abs difference %.2e over %d checks\n',
  max(d), length(d)))
stopifnot(max(d) < 1e-10)

set.seed(20260806L)
cells <- list(c(3, 3, 6), c(4, 3, 5), c(5, 3, 4), c(4, 4, 4),
  c(3, 4, 6), c(5, 4, 3), c(3, 3, 12), c(4, 3, 9), c(5, 3, 7),
  c(4, 4, 6), c(3, 5, 6), c(6, 3, 5), c(3, 4, 10), c(5, 5, 4),
  c(6, 4, 5), c(6, 5, 5), c(5, 5, 7))
res <- list()
for (cell in cells) {
  m <- cell[1]; cc <- cell[2]; rho <- cell[3]
  for (r in 1:5) {
    dat <- rand_rxc(m, cc, rho)
    if (any(colSums(dat) == 0L)) next
    ws <- fexact_ws(dat)
    t1 <- system.time(k1(dat))[['elapsed']]
    nt <- if (t1 > 1) 3L else if (t1 > 0.02) 9L else 25L
    mb <- microbenchmark(v1 = k1(dat), v2 = k2(dat), sweep = ksw(dat),
      fisher = fisher.test(dat, workspace = ws), times = nt,
      control = list(order = 'random'))
    med <- tapply(mb$time, mb$expr, median) / 1e3
    res[[length(res) + 1L]] <- data.frame(m = m, c = cc, rho = rho,
      workspace = ws, us_v1 = med[['v1']], us_v2 = med[['v2']],
      us_sweep = med[['sweep']], us_fisher = med[['fisher']])
  }
}
res <- do.call(rbind, res)
write.csv(res, file.path('analysis', 'data', 'derived_data',
  'rxc_net_simple2_timing.csv'), row.names = FALSE)
agg <- do.call(rbind, lapply(split(res, list(res$m, res$c, res$rho),
  drop = TRUE), function(d) data.frame(m = d$m[1], c = d$c[1],
  rho = d$rho[1], v1_us = median(d$us_v1), v2_us = median(d$us_v2),
  sweep_us = median(d$us_sweep), fisher_us = median(d$us_fisher))))
print(agg[order(agg$c, agg$m, agg$rho), ], row.names = FALSE, digits = 3)
cat(sprintf(paste0('\nMedian ratios over %d tables: v2/v1 %.2f, ',
  'v2/sweep %.2f, v2/fisher.test %.2f\n'), nrow(res),
  median(res$us_v2 / res$us_v1), median(res$us_v2 / res$us_sweep),
  median(res$us_v2 / res$us_fisher)))

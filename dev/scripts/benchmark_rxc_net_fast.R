## Correctness and timing of the three readable network kernels
## (.rxc_net_simple_cpp, .rxc_net_simple2_cpp, .rxc_net_fast_cpp)
## against .rxc_net_sweep_cpp and fisher.test() at its default
## workspace (raised only when a table needs it).
##
## The fast kernel is timed with the shorter margin as rows (its
## default) and with automatic orientation. Two table families are
## used:
## 'tied' tables, in which every row has the same total (the design
## of the earlier benchmarks, which favors row symmetry), and 'free'
## tables, drawn as one multinomial sample over a random
## row-by-column probability pattern, so that no margin is tied by
## construction.
##
## Usage:
##   FISHER_O2_LIB=<lib> Rscript analysis/scripts/benchmark_rxc_net_fast.R
## Output: analysis/data/derived_data/rxc_net_fast_timing.csv

suppressMessages(library(microbenchmark))
o2_lib <- Sys.getenv('FISHER_O2_LIB')
stopifnot(nzchar(o2_lib))
library(fisherexacttestrx2, lib.loc = o2_lib)
ns <- asNamespace('fisherexacttestrx2')
k1 <- get('.rxc_net_simple_cpp', ns)
k2 <- get('.rxc_net_simple2_cpp', ns)
k3 <- get('.rxc_net_fast_cpp', ns)
ksw <- get('.rxc_net_sweep_cpp', ns)

rand_tied <- function(m, c, rho) {
  y <- matrix(0L, m, c)
  for (i in 1:m) {
    draw <- sample.int(c, rho, replace = TRUE)
    for (j in 1:c) y[i, j] <- sum(draw == j)
  }
  y
}
rand_free <- function(m, c, n) {
  pr <- outer(rgamma(m, 2), rgamma(c, 2))
  matrix(as.integer(rmultinom(1, n, pr / sum(pr))), m, c)
}
fexact_ws <- function(dat) {
  for (ws in c(2e5, 2e6, 2e7, 2e8)) {
    ok <- tryCatch({ fisher.test(dat, workspace = ws); TRUE },
      error = function(e) FALSE)
    if (ok) return(ws)
  }
  NA
}

## Correctness of the fast kernel in all three orientation modes.
set.seed(20260807L)
d <- c()
for (m in 2:6) for (cc in 2:6) for (r in 1:4) {
  for (dat in list(rand_tied(m, cc, sample(2:6, 1)),
    rand_free(m, cc, sample(10:30, 1)))) {
    if (sum(dat) < 2L) next
    ref <- fisher.test(dat, workspace = 2e8)$p.value
    d <- c(d, abs(k3(dat) - ref), abs(k3(dat, 0L) - ref),
      abs(k3(dat, 1L) - ref))
  }
}
for (dat in list(diag(5L, 3), diag(1L, 4), matrix(2L, 4, 4),
  matrix(c(3L, 0L, 2L, 0L, 0L, 0L, 1L, 0L, 4L), 3))) {
  ref <- fisher.test(dat, workspace = 2e8)$p.value
  d <- c(d, abs(k3(dat) - ref), abs(k3(dat, 1L) - ref))
}
rel <- sapply(c(8L, 16L, 20L), function(k) {
  dat <- diag(k, 3); storage.mode(dat) <- 'integer'
  abs(k3(dat) - k1(dat)) / k1(dat)
})
cat(sprintf(paste0('Fast kernel: max |p - fisher.test| %.2e over %d ',
  'checks; max relative difference from v1 at small p %.2e\n'),
  max(d), length(d), max(rel)))
stopifnot(max(d) < 1e-10, max(rel) < 1e-9)

## Timing.
set.seed(20260806L)
specs <- list(
  list('tied', 3, 3, 6), list('tied', 4, 3, 5), list('tied', 3, 3, 12),
  list('tied', 4, 3, 9), list('tied', 5, 3, 7), list('tied', 6, 3, 5),
  list('tied', 3, 4, 10), list('tied', 4, 4, 6), list('tied', 6, 4, 5),
  list('tied', 5, 5, 4), list('tied', 5, 5, 7), list('tied', 6, 5, 5),
  list('tied', 7, 5, 5), list('tied', 6, 6, 5),
  list('free', 3, 3, 40), list('free', 4, 3, 36), list('free', 5, 3, 35),
  list('free', 3, 4, 40), list('free', 4, 4, 30), list('free', 6, 4, 30),
  list('free', 5, 5, 30), list('free', 6, 5, 30), list('free', 6, 6, 28))
res <- list()
for (s in specs) {
  for (r in 1:5) {
    dat <- if (s[[1]] == 'tied') rand_tied(s[[2]], s[[3]], s[[4]]) else
      rand_free(s[[2]], s[[3]], s[[4]])
    if (any(colSums(dat) == 0L) || any(rowSums(dat) == 0L)) next
    ws <- fexact_ws(dat)
    t1 <- system.time(k1(dat))[['elapsed']]
    if (t1 > 20) next
    nt <- if (t1 > 1) 3L else if (t1 > 0.02) 9L else 25L
    mb <- microbenchmark(v1 = k1(dat), v2 = k2(dat), v3 = k3(dat),
      v3_auto = k3(dat, 2L), sweep = ksw(dat),
      fisher = fisher.test(dat, workspace = ws), times = nt,
      control = list(order = 'random'))
    med <- tapply(mb$time, mb$expr, median) / 1e3
    res[[length(res) + 1L]] <- data.frame(kind = s[[1]], m = s[[2]],
      c = s[[3]], n = sum(dat), workspace = ws, us_v1 = med[['v1']],
      us_v2 = med[['v2']], us_v3 = med[['v3']],
      us_v3_auto = med[['v3_auto']], us_sweep = med[['sweep']],
      us_fisher = med[['fisher']])
  }
}
res <- do.call(rbind, res)
write.csv(res, file.path('analysis', 'data', 'derived_data',
  'rxc_net_fast_timing.csv'), row.names = FALSE)
agg <- do.call(rbind, lapply(split(res, list(res$kind, res$m, res$c),
  drop = TRUE), function(d) data.frame(kind = d$kind[1], m = d$m[1],
  c = d$c[1], v1 = median(d$us_v1), v2 = median(d$us_v2),
  v3 = median(d$us_v3), v3_auto = median(d$us_v3_auto),
  sweep = median(d$us_sweep), fisher = median(d$us_fisher))))
print(agg[order(agg$kind, agg$c, agg$m), ], row.names = FALSE, digits = 3)
for (k in c('tied', 'free')) {
  x <- res[res$kind == k, ]
  cat(sprintf(paste0('\n%s (%d tables): median v3/v1 %.2f, v3/v2 %.2f, ',
    'v3/v3_auto %.2f, v3/sweep %.2f, v3/fisher.test %.2f; ',
    'v3 faster than fisher.test on %d'), k, nrow(x),
    median(x$us_v3 / x$us_v1), median(x$us_v3 / x$us_v2),
    median(x$us_v3 / x$us_v3_auto), median(x$us_v3 / x$us_sweep),
    median(x$us_v3 / x$us_fisher), sum(x$us_v3 < x$us_fisher)))
}
cat('\n')

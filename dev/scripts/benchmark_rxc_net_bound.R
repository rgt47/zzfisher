## Correctness and timing of version 4 of the readable network kernel
## (.rxc_net_bound_cpp: states built only when reached, transitions
## classified with bounds), with and without its exact fallback,
## against version 3 (.rxc_net_fast_cpp), .rxc_net_sweep_cpp and
## fisher.test() at its default workspace. Same 'tied' and 'free'
## table families and seeds as benchmark_rxc_net_fast.R.
##
## Usage:
##   FISHER_O2_LIB=<lib> Rscript analysis/scripts/benchmark_rxc_net_bound.R
## Output: analysis/data/derived_data/rxc_net_bound_timing.csv

suppressMessages(library(microbenchmark))
o2_lib <- Sys.getenv('FISHER_O2_LIB')
stopifnot(nzchar(o2_lib))
library(fisherexacttestrx2, lib.loc = o2_lib)
ns <- asNamespace('fisherexacttestrx2')
k1 <- get('.rxc_net_simple_cpp', ns)
k3 <- get('.rxc_net_fast_cpp', ns)
k4 <- get('.rxc_net_bound_cpp', ns)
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

set.seed(20260807L)
d <- c()
for (m in 2:6) for (cc in 2:6) for (r in 1:4) {
  for (dat in list(rand_tied(m, cc, sample(2:6, 1)),
    rand_free(m, cc, sample(10:30, 1)))) {
    if (sum(dat) < 2L) next
    ref <- fisher.test(dat, workspace = 2e8)$p.value
    d <- c(d, abs(k4(dat) - ref), abs(k4(dat, TRUE) - ref))
  }
}
for (dat in list(diag(5L, 3), diag(1L, 4), matrix(2L, 4, 4),
  matrix(c(3L, 0L, 2L, 0L, 0L, 0L, 1L, 0L, 4L), 3))) {
  ref <- fisher.test(dat, workspace = 2e8)$p.value
  d <- c(d, abs(k4(dat) - ref), abs(k4(dat, TRUE) - ref))
}
rel <- sapply(c(8L, 16L, 20L), function(k) {
  dat <- diag(k, 3); storage.mode(dat) <- 'integer'
  max(abs(k4(dat) - k1(dat)), abs(k4(dat, TRUE) - k1(dat))) / k1(dat)
})
cat(sprintf(paste0('Version 4: max |p - fisher.test| %.2e over %d ',
  'checks; max relative difference from v1 at small p %.2e\n'),
  max(d), length(d), max(rel)))
stopifnot(max(d) < 1e-10, max(rel) < 1e-9)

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
    mb <- microbenchmark(v3 = k3(dat), v4 = k4(dat),
      v4_exact = k4(dat, TRUE), sweep = ksw(dat),
      fisher = fisher.test(dat, workspace = ws), times = nt,
      control = list(order = 'random'))
    med <- tapply(mb$time, mb$expr, median) / 1e3
    res[[length(res) + 1L]] <- data.frame(kind = s[[1]], m = s[[2]],
      c = s[[3]], n = sum(dat), workspace = ws, us_v3 = med[['v3']],
      us_v4 = med[['v4']], us_v4_exact = med[['v4_exact']],
      us_sweep = med[['sweep']], us_fisher = med[['fisher']])
  }
}
res <- do.call(rbind, res)
write.csv(res, file.path('analysis', 'data', 'derived_data',
  'rxc_net_bound_timing.csv'), row.names = FALSE)
agg <- do.call(rbind, lapply(split(res, list(res$kind, res$m, res$c),
  drop = TRUE), function(d) data.frame(kind = d$kind[1], m = d$m[1],
  c = d$c[1], v3 = median(d$us_v3), v4 = median(d$us_v4),
  v4_exact = median(d$us_v4_exact), sweep = median(d$us_sweep),
  fisher = median(d$us_fisher))))
print(agg[order(agg$kind, agg$c, agg$m), ], row.names = FALSE, digits = 3)
for (k in c('tied', 'free')) {
  x <- res[res$kind == k, ]
  best4 <- pmin(x$us_v4, x$us_v4_exact)
  cat(sprintf(paste0('\n%s (%d tables): median v4/v3 %.2f, ',
    'v4_exact/v3 %.2f, v4/fisher.test %.2f, v4_exact/fisher.test %.2f; ',
    'faster than fisher.test: v4 %d, v4_exact %d'), k, nrow(x),
    median(x$us_v4 / x$us_v3), median(x$us_v4_exact / x$us_v3),
    median(x$us_v4 / x$us_fisher), median(x$us_v4_exact / x$us_fisher),
    sum(x$us_v4 < x$us_fisher), sum(x$us_v4_exact < x$us_fisher)))
}
cat('\n')

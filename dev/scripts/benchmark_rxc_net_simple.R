## Correctness and timing of the readable network kernel
## (src/rxc_net_simple.cpp) against fisher.test() and the two m x c
## kernels of paper 02 (.rxc_tree_memo_cpp, .rxc_net_sweep_cpp).
##
## Usage (release build, per the protocol of paper 04's appendix):
##   R CMD INSTALL --library=<lib> .
##   FISHER_O2_LIB=<lib> Rscript analysis/scripts/benchmark_rxc_net_simple.R
##
## fisher.test() times include its R-level overhead (argument checks,
## the .Call, building the htest object), so its column is an upper
## bound on FEXACT's own time; see paper 04's appendix.
##
## Output: analysis/data/derived_data/rxc_net_simple_correctness.csv,
##         analysis/data/derived_data/rxc_net_simple_timing.csv

suppressMessages(library(microbenchmark))
o2_lib <- Sys.getenv('FISHER_O2_LIB')
stopifnot(nzchar(o2_lib))
library(fisherexacttestrx2, lib.loc = o2_lib)
ns <- asNamespace('fisherexacttestrx2')
k_simple <- get('.rxc_net_simple_cpp', ns)
k_tree <- get('.rxc_tree_memo_cpp', ns)
k_sweep <- get('.rxc_net_sweep_cpp', ns)
fx <- function(dat) fisher.test(dat, workspace = 2e8)$p.value
out_dir <- file.path('analysis', 'data', 'derived_data')

rand_rxc <- function(m, c, rho) {
  y <- matrix(0L, m, c)
  for (i in 1:m) {
    draw <- sample.int(c, rho, replace = TRUE)
    for (j in 1:c) y[i, j] <- sum(draw == j)
  }
  y
}

## Part 1: agreement with fisher.test over random and degenerate
## tables, including m x 2 and tables with empty rows or columns.
set.seed(20260807L)
chk <- list()
add_chk <- function(dat) {
  ref <- fx(dat)
  got <- k_simple(dat)
  chk[[length(chk) + 1L]] <<- data.frame(m = nrow(dat), c = ncol(dat),
    n = sum(dat), p_fisher = ref, p_simple = got, abs_diff = abs(got - ref))
}
for (m in 2:5) for (cc in 2:5) for (rho in c(2, 4, 6)) for (r in 1:5) {
  dat <- rand_rxc(m, cc, rho)
  if (sum(dat) < 2L) next
  add_chk(dat)
}
for (dat in list(diag(5L, 3), diag(1L, 3), diag(8L, 4),
  matrix(c(10L, 0L, 0L, 0L, 0L, 0L, 0L, 0L, 0L, 0L, 0L, 3L), 3),
  matrix(c(3L, 0L, 2L, 0L, 0L, 0L, 1L, 0L, 4L), 3),
  matrix(c(1L, 2L, 3L, 4L, 5L, 6L), 2), t(matrix(1:12, 3)))) {
  storage.mode(dat) <- 'integer'
  add_chk(dat)
}
chk <- do.call(rbind, chk)
write.csv(chk, file.path(out_dir, 'rxc_net_simple_correctness.csv'),
  row.names = FALSE)
cat(sprintf('Agreement: %d tables, max |simple - fisher.test| = %.2e\n',
  nrow(chk), max(chk$abs_diff)))
stopifnot(max(chk$abs_diff) < 1e-10)

## Part 2: small p-values against log-space brute force on 3 x 3
## diagonal tables, by relative error.
brute_p <- function(dat) {
  r <- rowSums(dat); cc <- colSums(dat); n <- sum(dat)
  lc <- sum(lfactorial(r)) + sum(lfactorial(cc)) - lfactorial(n)
  lp_obs <- lc - sum(lfactorial(dat))
  lps <- c()
  for (a in 0:min(r[1], cc[1])) for (b in 0:min(r[1] - a, cc[2])) {
    y13 <- r[1] - a - b
    if (y13 > cc[3]) next
    for (d in 0:min(r[2], cc[1] - a)) for (e in 0:min(r[2] - d, cc[2] - b)) {
      y23 <- r[2] - d - e
      if (y23 < 0 || y23 > cc[3] - y13) next
      y3 <- c(cc[1] - a - d, cc[2] - b - e, cc[3] - y13 - y23)
      if (any(y3 < 0)) next
      lps <- c(lps, lc - sum(lfactorial(c(a, b, y13, d, e, y23, y3))))
    }
  }
  keep <- lps <= lp_obs + log1p(3.45254e-7)
  mx <- max(lps[keep])
  exp(mx) * sum(exp(lps[keep] - mx))
}
small <- do.call(rbind, lapply(c(4L, 8L, 12L, 16L, 20L), function(k) {
  dat <- diag(k, 3)
  storage.mode(dat) <- 'integer'
  pb <- brute_p(dat)
  ps <- k_simple(dat)
  data.frame(k = k, p_brute = pb, p_simple = ps,
    rel_err = abs(ps - pb) / pb)
}))
print(small, row.names = FALSE, digits = 3)
stopifnot(max(small$rel_err) < 1e-9)

## Part 3: timing on seeded random tables.
set.seed(20260806L)
cells <- list(c(3, 3, 6), c(4, 3, 5), c(5, 3, 4), c(4, 4, 4),
  c(3, 4, 6), c(5, 4, 3), c(3, 3, 12), c(4, 3, 9), c(5, 3, 7),
  c(4, 4, 6), c(3, 5, 6), c(6, 3, 5), c(3, 4, 10), c(5, 5, 4),
  c(6, 4, 5))
tim <- list()
for (cell in cells) {
  m <- cell[1]; cc <- cell[2]; rho <- cell[3]
  for (r in 1:5) {
    dat <- rand_rxc(m, cc, rho)
    if (any(colSums(dat) == 0L)) next
    t_tree <- system.time(k_tree(dat))[['elapsed']]
    run_tree <- t_tree < 10
    t1 <- system.time(k_simple(dat))[['elapsed']]
    nt <- if (max(t1, if (run_tree) t_tree else 0) > 1) 3L else
      if (t1 > 0.02) 7L else 25L
    exprs <- list(simple = quote(k_simple(dat)), sweep = quote(k_sweep(dat)),
      fisher = quote(fx(dat)))
    if (run_tree) exprs$tree <- quote(k_tree(dat))
    mb <- microbenchmark(list = exprs, times = nt,
      control = list(order = 'random'))
    med <- tapply(mb$time, mb$expr, median) / 1e3
    tim[[length(tim) + 1L]] <- data.frame(m = m, c = cc, rho = rho,
      n = sum(dat), p = k_simple(dat), us_simple = med[['simple']],
      us_sweep = med[['sweep']], us_fisher = med[['fisher']],
      us_tree = if (run_tree) med[['tree']] else NA)
  }
  cat(sprintf('cell m=%d c=%d rho=%d done\n', m, cc, rho))
}
tim <- do.call(rbind, tim)
write.csv(tim, file.path(out_dir, 'rxc_net_simple_timing.csv'),
  row.names = FALSE)
agg <- do.call(rbind, lapply(split(tim, list(tim$m, tim$c, tim$rho),
  drop = TRUE), function(d) data.frame(m = d$m[1], c = d$c[1],
  rho = d$rho[1], tables = nrow(d),
  simple_us = median(d$us_simple), sweep_us = median(d$us_sweep),
  tree_us = median(d$us_tree), fisher_us = median(d$us_fisher))))
agg <- agg[order(agg$c, agg$m, agg$rho), ]
print(agg, row.names = FALSE, digits = 3)
cat(sprintf(paste0('\nMedian time ratios over %d tables: simple/sweep %.2f,',
  ' simple/tree %.2f, simple/fisher.test %.2f\n'), nrow(tim),
  median(tim$us_simple / tim$us_sweep),
  median(tim$us_simple / tim$us_tree, na.rm = TRUE),
  median(tim$us_simple / tim$us_fisher)))

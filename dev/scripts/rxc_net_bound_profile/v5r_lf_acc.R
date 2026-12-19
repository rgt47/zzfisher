## Accuracy at large totals: the kernel with the plain running sum of
## logs (v5r_base) and with the compensated sum (v5r_lfsum) against a
## reference computed from dhyper() on 2 x 2 tables, and against each
## other and fisher.test() on 2 x 3 tables, for totals from 1e2 to 1e6.
## usage: Rscript v5r_lf_acc.R
## Output: analysis/data/derived_data/rxc_net_bound_profile/v5r_lf_acc.csv
here <- dirname(normalizePath(sub('--file=', '',
  grep('--file=', commandArgs(FALSE), value = TRUE))))
out <- file.path(here, '..', '..', 'data', 'derived_data',
  'rxc_net_bound_profile')
Sys.setenv(PKG_CXXFLAGS = '-O2')
for (f in c('v5r_base.cpp', 'v5r_lfsum.cpp')) Rcpp::sourceCpp(
  file.path(here, f), cacheDir = file.path(tempdir(), 'build'))
ref22 <- function(x) {
  r1 <- sum(x[1, ]); r2 <- sum(x[2, ]); c1 <- sum(x[, 1])
  k <- max(0, c1 - r2):min(r1, c1)
  d <- dhyper(k, r1, r2, c1)
  sum(d[d <= dhyper(x[1, 1], r1, r2, c1) * (1 + 3.45254e-7)])
}
res <- list()
set.seed(20261128L)
for (n in c(1e2, 1e3, 1e4, 1e5, 1e6)) for (r in 1:3) {
  a <- matrix(as.integer(rmultinom(1, n, c(.3, .2, .22, .28))), 2)
  p0 <- ref22(a)
  res[[length(res) + 1L]] <- data.frame(shape = '2x2', n = n,
    rel_base = abs(v5r_base(a) - p0) / p0,
    rel_lfsum = abs(v5r_lfsum(a) - p0) / p0,
    rel_fisher = abs(fisher.test(a)$p.value - p0) / p0)
  if (n <= 1e4) {
    b <- matrix(as.integer(rmultinom(1, n, c(.2, .15, .18, .17, .14, .16))), 2)
    pf <- fisher.test(b, workspace = 2e8)$p.value
    res[[length(res) + 1L]] <- data.frame(shape = '2x3', n = n,
      rel_base = abs(v5r_base(b) - pf) / pf,
      rel_lfsum = abs(v5r_lfsum(b) - pf) / pf, rel_fisher = NA)
  }
}
res <- do.call(rbind, res)
write.csv(res, file.path(out, 'v5r_lf_acc.csv'), row.names = FALSE)
print(aggregate(cbind(rel_base, rel_lfsum) ~ shape + n, res,
  function(v) signif(max(v), 2)))
cat('2 x 2: fisher.test max relative error vs dhyper reference',
  signif(max(res$rel_fisher, na.rm = TRUE), 2), '\n')

## Plain against compensated accumulation of the p-value (v5r_base
## against v5r_ksum): relative difference of the two p-values on the
## check, grid, wide and small-p tables and on heavier tables. The
## compensated sum is the more accurate of the two, so the difference
## estimates the rounding error of the plain sum.
## usage: Rscript v5r_ksum_acc.R
## Output: analysis/data/derived_data/rxc_net_bound_profile/
##   v5r_ksum_acc.csv
here <- dirname(normalizePath(sub('--file=', '',
  grep('--file=', commandArgs(FALSE), value = TRUE))))
out <- file.path(here, '..', '..', 'data', 'derived_data',
  'rxc_net_bound_profile')
Sys.setenv(PKG_CXXFLAGS = '-O2')
for (f in c('v5r_base.cpp', 'v5r_ksum.cpp')) Rcpp::sourceCpp(
  file.path(here, f), cacheDir = file.path(tempdir(), 'build'))
source(file.path(here, 'v5x_tables.R'))
set.seed(20261127L)
hv <- list()
for (s in list(c(6, 6, 60), c(7, 7, 50), c(5, 5, 90), c(6, 6, 40)))
  for (r in 1:2) hv[[sprintf('hv_%dx%d_n%d_%d', s[1], s[2], s[3], r)]] <-
    rand_free(s[1], s[2], s[3])
all <- c(check, grid, wide, smallp, hv)
res <- do.call(rbind, lapply(names(all), function(nm) {
  x <- as_int(all[[nm]])
  a <- v5r_base(x); b <- v5r_ksum(x)
  data.frame(table = nm, p = b, rel_diff = abs(a - b) / b)
}))
write.csv(res, file.path(out, 'v5r_ksum_acc.csv'), row.names = FALSE)
cat(sprintf('%d tables: max relative difference plain vs compensated %.2e; median %.2e; over 1e-13 on %d\n',
  nrow(res), max(res$rel_diff), median(res$rel_diff), sum(res$rel_diff > 1e-13)))
print(head(res[order(-res$rel_diff), ], 5), row.names = FALSE)

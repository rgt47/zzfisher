## Cost of the interrupt check added inside fill() on 2026-11-25:
## version 5 and the lean kernel, each before and after the change,
## timed together on the 200 random tables and the 51 profiling
## tables (v5x_tables.R), interleaved in random order, medians.
##
## usage (from this folder): Rscript intr_time.R
## Output: analysis/data/derived_data/rxc_net_bound_profile/intr_time.csv
here <- dirname(normalizePath(sub('--file=', '',
  grep('--file=', commandArgs(FALSE), value = TRUE))))
out <- file.path(here, '..', '..', 'data', 'derived_data',
  'rxc_net_bound_profile')
suppressMessages(library(microbenchmark))
Sys.setenv(PKG_CXXFLAGS = '-O2')
cache <- file.path(tempdir(), 'build')
ks <- c('intr_v5_old', 'intr_v5_new', 'intr_lean_old', 'intr_lean_new')
for (k in ks) Rcpp::sourceCpp(file.path(here, paste0(k, '.cpp')),
  cacheDir = cache)
source(file.path(here, 'v5x_tables.R'))
all <- c(prof, grid)
res <- list()
for (nm in names(all)) {
  x <- as_int(all[[nm]])
  p <- sapply(ks, function(k) get(k)(x))
  stopifnot(max(abs(p - p[1])) < 1e-12)
  t1 <- system.time(intr_v5_old(x))[['elapsed']]
  nt <- if (t1 > 0.02) 11L else if (t1 > 0.002) 31L else 201L
  ex <- lapply(ks, function(k) call(k, quote(x)))
  names(ex) <- ks
  for (e in ex) eval(e)
  mb <- suppressWarnings(microbenchmark(list = ex, times = nt,
    control = list(order = 'random')))
  med <- tapply(mb$time, mb$expr, median) / 1e3
  res[[nm]] <- data.frame(table = nm, m = nrow(x), c = ncol(x),
    n = sum(x), t(med[ks]))
}
res <- do.call(rbind, res)
rownames(res) <- NULL
write.csv(res, file.path(out, 'intr_time.csv'), row.names = FALSE)
for (k in c('v5', 'lean')) {
  r <- res[[paste0('intr_', k, '_new')]] / res[[paste0('intr_', k, '_old')]]
  cat(sprintf('%-4s new/old: median %.3f, IQR %.3f-%.3f, max %.2f, total %.3f\n',
    k, median(r), quantile(r, .25), quantile(r, .75), max(r),
    sum(res[[paste0('intr_', k, '_new')]]) /
      sum(res[[paste0('intr_', k, '_old')]])))
}

## Merge tolerance and merge mode (v5_tol.cpp): classes, p-values and
## time for tolerances from 1e-300 (exact ties only, the reference) to
## FEXACT's 3.45254e-7, and for the three ways of combining classes.
## Times are medians, interleaved per table.
##
## usage: Rscript v5_tol.R
## Output: analysis/data/derived_data/rxc_net_bound_profile/
##   v5_tol_classes.csv, v5_tol_time.csv
here <- dirname(normalizePath(sub('--file=', '',
  grep('--file=', commandArgs(FALSE), value = TRUE))))
out <- file.path(here, '..', '..', 'data', 'derived_data',
  'rxc_net_bound_profile')
suppressMessages(library(microbenchmark))
Sys.setenv(PKG_CXXFLAGS = '-O2')
Rcpp::sourceCpp(file.path(here, 'v5_tol.cpp'),
  cacheDir = file.path(tempdir(), 'build'))
source(file.path(here, 'tables.R'))
tabs <- c(tabs, list(sp_diag8 = diag(8L, 3), sp_diag16 = diag(16L, 3),
  sp_diag20 = diag(20L, 3)))
C_Fexact <- stats:::C_Fexact
fx <- function(x) .Call(C_Fexact, x, c(-1, 100, 0), 2e5, 30L)
grid <- expand.grid(tol = c(1e-300, 1e-10, 1e-9, 1e-8, 1e-7, 3.45254e-7),
  mode = 0:2)
res <- list()
for (nm in names(tabs)) {
  x <- tabs[[nm]]; storage.mode(x) <- 'integer'
  ref <- v5x(x, 1e-300, 0L)
  pfx <- tryCatch(fx(x), error = function(e) NA)
  for (g in seq_len(nrow(grid))) {
    s <- v5x(x, grid$tol[g], grid$mode[g], stats = TRUE)
    res[[length(res) + 1]] <- data.frame(table = nm, tol = grid$tol[g],
      mode = grid$mode[g], p = s$p, ref = ref, p_fexact = pfx,
      classes = sum(s$layers$classes), carried = sum(s$layers$carried))
  }
}
res <- do.call(rbind, res)
## timing: interleaved, tol in {1e-10, 3.45e-7}, modes 0-2
tm <- list()
for (nm in names(tabs)) {
  x <- tabs[[nm]]; storage.mode(x) <- 'integer'
  t1 <- system.time(v5x(x))[['elapsed']]
  reps <- if (t1 < 0.002) 201L else if (t1 < 0.05) 31L else 7L
  mb <- suppressWarnings(microbenchmark(times = reps,
    m0 = v5x(x, 1e-10, 0L), m1 = v5x(x, 1e-10, 1L), m2 = v5x(x, 1e-10, 2L),
    m0w = v5x(x, 3.45254e-7, 0L), m1w = v5x(x, 3.45254e-7, 1L),
    m2w = v5x(x, 3.45254e-7, 2L)))
  tm[[nm]] <- data.frame(table = nm, t(tapply(mb$time, mb$expr, median) / 1e3))
}
tm <- do.call(rbind, tm)
write.csv(res, file.path(out, 'v5_tol_classes.csv'), row.names = FALSE)
write.csv(tm, file.path(out, 'v5_tol_time.csv'), row.names = FALSE)

r <- res
r$rel <- abs(r$p - r$ref) / r$ref
r$relfx <- abs(r$p_fexact - r$ref) / r$ref
base <- r[r$tol == 1e-10 & r$mode == 0, c('table', 'classes')]
r <- merge(r, base, by = 'table', suffixes = c('', '_base'))
cat('max rel error vs tol=0 reference, and class ratio vs tol 1e-10 mode 0\n')
print(aggregate(cbind(rel, cls = classes / classes_base) ~ tol + mode, r,
  function(v) signif(c(max = max(v), med = median(v)), 2)))
cat('FEXACT max rel error vs reference:', signif(max(r$relfx, na.rm = TRUE), 2), '\n')
cat('\ntiming relative to mode 0 at tol 1e-10, median by group\n')
grp <- ifelse(grepl('^mp', tm$table), 'classical', ifelse(grepl('^sp', tm$table),
  'small_p', ifelse(grepl('3x3|3x4|4x3|4x4', tm$table), 'small', 'larger')))
k <- c('m1', 'm2', 'm0w', 'm1w', 'm2w')
print(round(sapply(split(tm, grp), function(d) sapply(k, function(v)
  median(d[[v]] / d$m0))), 2))
print(cbind(tm['table'], round(tm[k] / tm$m0, 2))[grepl('^mp', tm$table), ])

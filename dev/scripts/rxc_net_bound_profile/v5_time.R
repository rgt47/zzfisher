## Times version 5 against version 4 and raw FEXACT on the profiling
## tables: the package builds of .rxc_net_bound_cpp and
## .rxc_net_bound2_cpp, the seven stage snapshots of version 5
## (Rcpp::sourceCpp at -O2), and FEXACT through .Call at the smallest
## workspace that succeeds, trying R's default of 2e5 first. All
## kernels are timed interleaved within one microbenchmark call per
## table; medians in microseconds.
##
## usage: FISHER_O2_LIB=<lib> Rscript v5_time.R
## Output: analysis/data/derived_data/rxc_net_bound_profile/v5_time.csv
here <- dirname(normalizePath(sub('--file=', '',
  grep('--file=', commandArgs(FALSE), value = TRUE))))
out <- file.path(here, '..', '..', 'data', 'derived_data',
  'rxc_net_bound_profile')
dir.create(out, showWarnings = FALSE)
o2 <- Sys.getenv('FISHER_O2_LIB')
stopifnot(nzchar(o2))
suppressMessages(library(microbenchmark))
ns <- asNamespace(loadNamespace('fisherexacttestrx2', lib.loc = o2))
v4 <- get('.rxc_net_bound_cpp', ns)
v5 <- get('.rxc_net_bound2_cpp', ns)
Sys.setenv(PKG_CXXFLAGS = '-O2')
cache <- file.path(tempdir(), 'build')
for (k in 1:7)
  Rcpp::sourceCpp(file.path(here, sprintf('v5_stage%d.cpp', k)),
    cacheDir = cache)
source(file.path(here, 'tables.R'))
C_Fexact <- stats:::C_Fexact
fx <- function(x, ws) .Call(C_Fexact, x, c(-1, 100, 0), ws, 30L)
ws_of <- function(x) {
  for (ws in c(2e5, 2e6, 2e7)) if (!is.na(tryCatch(fx(x, ws),
    error = function(e) NA))) return(ws)
  NA
}
res <- list()
for (nm in names(tabs)) {
  x <- tabs[[nm]]; ws <- ws_of(x)
  t1 <- system.time(v4(x))[['elapsed']]
  reps <- if (t1 < 0.002) 201L else if (t1 < 0.05) 31L else 7L
  mb <- suppressWarnings(microbenchmark(fexact = fx(x, ws), v4 = v4(x),
    s1 = v5_s1(x), s2 = v5_s2(x), s3 = v5_s3(x), s4 = v5_s4(x),
    s5 = v5_s5(x), s6 = v5_s6(x), s7 = v5_s7(x), v5 = v5(x), times = reps))
  med <- tapply(mb$time, mb$expr, median) / 1e3
  res[[nm]] <- data.frame(table = nm, m = nrow(x), c = ncol(x),
    n = sum(x), ws = ws, reps = reps, t(med))
}
res <- do.call(rbind, res); rownames(res) <- NULL
res$group <- ifelse(grepl('^mp_', res$table), 'classical',
  ifelse(res$m * res$c <= 16, 'small (m x c <= 16)',
    'larger (6x4 to 6x6)'))
write.csv(res, file.path(out, 'v5_time.csv'), row.names = FALSE)
k <- c('v4', 's1', 's2', 's3', 's4', 's5', 's6', 's7', 'v5')
cat('median time / FEXACT by group\n')
print(round(sapply(split(res, res$group), function(d)
  sapply(k, function(v) median(d[[v]] / d$fexact))), 2))
cat('\nclassical problems, time / FEXACT\n')
cl <- res[res$group == 'classical', ]
print(cbind(cl[c('table', 'fexact')], round(cl[k] / cl$fexact, 2)),
  row.names = FALSE)
cat('\nper size, median v4 and v5 time / FEXACT\n')
res$size <- paste0(res$m, 'x', res$c)
fr <- res[res$group != 'classical', ]
print(aggregate(cbind(v4 = v4 / fexact, v5 = v5 / fexact) ~ size, fr,
  function(v) round(median(v), 2)))
cat('\nv4 / v5 speedup: median', round(median(res$v4 / res$v5), 2),
  'range', round(range(res$v4 / res$v5), 2), '\n')

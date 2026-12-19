## Valz-Thompson bound ablation for version 5 (kernels from vtb_mk.py).
## Per table: p-values of every kernel against raw FEXACT and against
## the unchanged kernel; work counters (states built, classes after
## merging, classes carried, summed over layers); and paired timing of
## FEXACT and the four kernels in one microbenchmark call, random
## order, medians. Primary statistic: the per-table ratio of each
## variant to vtb_base.
##
## Sets: prof (51 profiling tables, incl. the classical problems),
## grid (paper 06's 200 random tables), held (100 held-out tables of
## the same design) and wide (12 tables with 8 to 15 columns); see
## v5x_tables.R.
##
## usage (from this folder): Rscript vtb_time.R [tag]
## Output: analysis/data/derived_data/rxc_net_bound_profile/
##   vtb_time[_tag].csv, vtb_counts[_tag].csv (the first run has no tag)
tag <- commandArgs(TRUE)
tag <- if (length(tag)) paste0('_', tag[1]) else ''
here <- dirname(normalizePath(sub('--file=', '',
  grep('--file=', commandArgs(FALSE), value = TRUE))))
out <- file.path(here, '..', '..', 'data', 'derived_data',
  'rxc_net_bound_profile')
suppressMessages(library(microbenchmark))
Sys.setenv(PKG_CXXFLAGS = '-O2')
cache <- file.path(tempdir(), 'build')
names_k <- c('base', 'nocap', 'no2', 'vt')
for (k in names_k) {
  Rcpp::sourceCpp(file.path(here, sprintf('vtb_%s.cpp', k)),
    cacheDir = cache)
  assign(paste0('k_', k), get(sprintf('vtb_%s', k)))
}
source(file.path(here, 'v5x_tables.R'))
all <- c(prof, grid, held, wide)
set_of <- rep(c('prof', 'grid', 'held', 'wide'),
  c(length(prof), length(grid), length(held), length(wide)))
C_Fexact <- stats:::C_Fexact
fx <- function(x, ws) .Call(C_Fexact, x, c(-1, 100, 0), ws, 30L)
ws_of <- function(x) {
  for (ws in c(2e5, 2e6, 2e7, 2e8)) if (!is.na(tryCatch(fx(x, ws),
    error = function(e) NA))) return(ws)
  NA
}
tim <- list()
cnt <- list()
for (t in seq_along(all)) {
  nm <- names(all)[t]
  x <- as_int(all[[nm]])
  ws <- ws_of(x)
  if (is.na(ws)) next
  p_ref <- fx(x, ws)
  p_base <- k_base(x)
  for (k in names_k) {
    s <- get(paste0('k_', k))(x, TRUE)
    stopifnot(abs(s$p - p_ref) < 1e-10)
    L <- s$layers
    cnt[[length(cnt) + 1L]] <- data.frame(set = set_of[t], table = nm,
      kernel = k, p = s$p, rel_base = abs(s$p - p_base) / p_base,
      built = if (is.null(L)) 0 else sum(L$built),
      classes = if (is.null(L)) 0 else sum(L$classes),
      carried = if (is.null(L)) 0 else sum(L$carried))
  }
  t1 <- system.time(k_base(x))[['elapsed']]
  nt <- if (t1 > 0.02) 11L else if (t1 > 0.002) 31L else 201L
  ## each kernel is bound to its own name, so every expression is a
  ## plain call like fx(x, ws)
  ex <- c(list(fexact = quote(fx(x, ws))),
    lapply(names_k, function(k) call(paste0('k_', k), quote(x))))
  names(ex) <- c('fexact', names_k)
  for (e in ex) eval(e)
  mb <- suppressWarnings(microbenchmark(list = ex, times = nt,
    control = list(order = 'random')))
  med <- tapply(mb$time, mb$expr, median) / 1e3
  tim[[nm]] <- data.frame(set = set_of[t], table = nm, m = nrow(x),
    c = ncol(x), n = sum(x), short = min(dim(x)), t(med))
}
tim <- do.call(rbind, tim)
rownames(tim) <- NULL
cnt <- do.call(rbind, cnt)
write.csv(tim, file.path(out, sprintf('vtb_time%s.csv', tag)), row.names = FALSE)
write.csv(cnt, file.path(out, sprintf('vtb_counts%s.csv', tag)), row.names = FALSE)
cat(sprintf('%d tables timed; max relative difference from base %.1e\n',
  nrow(tim), max(cnt$rel_base)))
for (k in names_k[-1]) {
  r <- tim[[k]] / tim$base
  cat(sprintf('%-6s / base: median %.3f, IQR %.3f-%.3f, max %.2f\n', k,
    median(r), quantile(r, .25), quantile(r, .75), max(r)))
}

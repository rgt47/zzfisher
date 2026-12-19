## C++ review copy of v5x_time.R: the unchanged kernel is v5r_base.cpp (the
## current src/rxc_net_bound2.cpp) and outputs carry the prefix v5r_.
## Paired timing of v5x variants against the unchanged kernel
## (v5r_base.cpp) and raw FEXACT (smallest workspace that succeeds,
## from 2e5), all in one microbenchmark call per table, random order,
## medians. The primary statistic is the per-table ratio of a variant
## to the base; fisher.test() is not in the mix.
##
## usage: Rscript v5r_time.R <tag> <sets> <name=file.cpp:export> ...
##   sets: comma-separated subset of prof, grid, side3, held, wide
## Output: analysis/data/derived_data/rxc_net_bound_profile/
##   v5r_time_<tag>.csv
args <- commandArgs(TRUE)
here <- dirname(normalizePath(sub('--file=', '',
  grep('--file=', commandArgs(FALSE), value = TRUE))))
out <- file.path(here, '..', '..', 'data', 'derived_data',
  'rxc_net_bound_profile')
suppressMessages(library(microbenchmark))
Sys.setenv(PKG_CXXFLAGS = '-O2')
cache <- file.path(tempdir(), 'build')
Rcpp::sourceCpp(file.path(here, 'v5r_base.cpp'), cacheDir = cache)
vars <- strsplit(args[-(1:2)], '[=:]')
kern <- list(base = v5r_base)
for (v in vars) {
  Rcpp::sourceCpp(file.path(here, v[2]), cacheDir = cache)
  kern[[v[1]]] <- get(v[3])
}
for (k in names(kern)) assign(paste0('k_', k), kern[[k]])
source(file.path(here, 'v5x_tables.R'))
sets <- strsplit(args[2], ',')[[1]]
all <- c(if ('prof' %in% sets) prof, if ('grid' %in% sets) grid,
  if ('side3' %in% sets) grid[sapply(grid, function(x) min(dim(x))) == 3],
  if ('held' %in% sets) held, if ('wide' %in% sets) wide)
C_Fexact <- stats:::C_Fexact
fx <- function(x, ws) .Call(C_Fexact, x, c(-1, 100, 0), ws, 30L)
ws_of <- function(x) {
  for (ws in c(2e5, 2e6, 2e7, 2e8)) if (!is.na(tryCatch(fx(x, ws),
    error = function(e) NA))) return(ws)
  NA
}
res <- list()
for (nm in names(all)) {
  x <- as_int(all[[nm]]); ws <- ws_of(x)
  if (is.na(ws)) next
  p_ref <- fx(x, ws)
  for (k in names(kern)) stopifnot(abs(kern[[k]](x) - p_ref) < 1e-10)
  t1 <- system.time(kern$base(x))[['elapsed']]
  nt <- if (t1 > 0.02) 11L else if (t1 > 0.002) 31L else 201L
  ## each kernel is bound to its own name, so every expression is a
  ## plain closure call like fx(x, ws)
  ex <- c(list(fexact = quote(fx(x, ws))), lapply(names(kern),
    function(k) call(paste0('k_', k), quote(x))))
  names(ex) <- c('fexact', names(kern))
  mb <- suppressWarnings(microbenchmark(list = ex, times = nt,
    control = list(order = 'random')))
  med <- tapply(mb$time, mb$expr, median) / 1e3
  res[[nm]] <- data.frame(table = nm, m = nrow(x), c = ncol(x),
    n = sum(x), short = min(dim(x)), t(med))
}
res <- do.call(rbind, res); rownames(res) <- NULL
write.csv(res, file.path(out, sprintf('v5r_time_%s.csv', args[1])),
  row.names = FALSE)
gm <- function(v) exp(mean(log(v)))
band <- cut(res$fexact, c(0, 10, 30, 100, 1000, Inf),
  labels = c('<10us', '10-30', '30-100', '100-1000', '>1ms'))
for (k in setdiff(names(kern), 'base')) {
  cat(sprintf('\n== %s: time / base (paired) and time / FEXACT\n', k))
  f <- function(d) round(c(n = nrow(d), vs_base_med = median(d[[k]] /
    d$base), vs_base_gm = gm(d[[k]] / d$base),
    base_fx_med = median(d$base / d$fexact),
    var_fx_med = median(d[[k]] / d$fexact),
    var_fx_gm = gm(d[[k]] / d$fexact),
    base_faster = sum(d$base < d$fexact),
    var_faster = sum(d[[k]] < d$fexact)), 3)
  print(rbind(t(sapply(split(res, res$short), f)), all = f(res)))
  print(t(sapply(split(res, band, drop = TRUE), f)))
}

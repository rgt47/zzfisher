## usage: FISHER_O2_LIB=<lib> Rscript run_counts.R
## Profile network-rxc-bound (version 4): timing against raw FEXACT,
## per-layer work counters, and an exact-bounds oracle.
here <- dirname(normalizePath(sub('--file=', '',
  grep('--file=', commandArgs(FALSE), value = TRUE))))
out <- file.path(here, '..', '..', 'data', 'derived_data',
  'rxc_net_bound_profile')
dir.create(out, showWarnings = FALSE)
o2 <- Sys.getenv('FISHER_O2_LIB')
stopifnot(nzchar(o2))
suppressMessages(library(microbenchmark))
ns <- asNamespace(loadNamespace('fisherexacttestrx2', lib.loc = o2))
v4_pkg <- get('.rxc_net_bound_cpp', ns)
cache <- file.path(tempdir(), 'build')
Rcpp::sourceCpp(file.path(here, 'v4_plain.cpp'), cacheDir = cache)
Rcpp::sourceCpp(file.path(here, 'v4_count.cpp'), cacheDir = cache)

C_Fexact <- stats:::C_Fexact
fexact_raw <- function(x, ws = 2e6) .Call(C_Fexact, x, c(-1, 100, 0), ws, 30L)
fexact_ok <- function(x) {
  for (ws in c(2e5, 2e6, 2e7, 2e8)) {
    p <- tryCatch(fexact_raw(x, ws), error = function(e) NA)
    if (!is.na(p)) return(c(p = p, ws = ws))
  }
  c(p = NA, ws = NA)
}
bench <- function(f) {
  t1 <- system.time(f())[['elapsed']]
  reps <- if (t1 < 0.01) 51L else if (t1 < 0.2) 11L else 3L
  median(microbenchmark(f(), times = reps)$time) / 1e3
}

source(file.path(here, 'tables.R'))
res <- list(); lay <- list()
for (nm in names(tabs)) {
  x <- tabs[[nm]]
  fx <- fexact_ok(x)
  us_fx <- bench(function() fexact_raw(x, fx[['ws']]))
  us_plain <- bench(function() v4_plain(x))
  us_pkg <- bench(function() v4_pkg(x))
  cnt <- v4_count(x, oracle = TRUE)
  L <- cnt$layers
  res[[nm]] <- data.frame(table = nm, kind = sub('_.*', '', nm),
    m = nrow(x), c = ncol(x), n = sum(x), p_fexact = fx[['p']],
    dev = abs(cnt$p - fx[['p']]), dev_plain = abs(v4_plain(x) - fx[['p']]),
    us_fexact = us_fx, us_v4 = us_plain, us_v4_pkg = us_pkg,
    ratio = us_plain / us_fx, built = sum(L$built),
    reached = sum(L$reached), fills = sum(L$fills),
    cls = sum(L$cls_post), carry = sum(L$carry),
    carry_xboth = sum(L$carry_xboth))
  lay[[nm]] <- cbind(table = nm, L)
  cat(sprintf('%-14s ratio %5.2f  fills %9.0f  carry %8.0f -> %8.0f\n',
    nm, us_plain / us_fx, sum(L$fills), sum(L$carry),
    sum(L$carry_xboth)))
}
res <- do.call(rbind, res); lay <- do.call(rbind, lay)
write.csv(res, file.path(out, 'counts_tables.csv'), row.names = FALSE)
write.csv(lay, file.path(out, 'counts_layers.csv'), row.names = FALSE)
cat('max dev', max(res$dev), max(res$dev_plain), '\n')
cat('plain / pkg time, median', median(res$us_v4 / res$us_v4_pkg), '\n')

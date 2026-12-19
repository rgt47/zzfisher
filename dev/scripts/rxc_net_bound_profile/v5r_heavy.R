## C++ review copy of v5x_heavy.R: the unchanged kernel is v5r_base.cpp (the
## current src/rxc_net_bound2.cpp) and outputs carry the prefix v5r_.
## The candidate against the unchanged kernel and raw FEXACT on the
## heavier tables of v5_heavy.R (same seed and specifications), median
## of three runs each. Reference p: FEXACT, or the network sweep kernel
## where FEXACT fails with an integer overflow.
##
## usage: FISHER_O2_LIB=<lib> Rscript v5r_heavy.R <name=file.cpp:export>
## Output: analysis/data/derived_data/rxc_net_bound_profile/
##   v5r_heavy_<name>.csv
args <- commandArgs(TRUE)
here <- dirname(normalizePath(sub('--file=', '',
  grep('--file=', commandArgs(FALSE), value = TRUE))))
out <- file.path(here, '..', '..', 'data', 'derived_data',
  'rxc_net_bound_profile')
o2 <- Sys.getenv('FISHER_O2_LIB')
stopifnot(nzchar(o2))
sweep <- get('.rxc_net_sweep_cpp',
  asNamespace(loadNamespace('fisherexacttestrx2', lib.loc = o2)))
Sys.setenv(PKG_CXXFLAGS = '-O2')
cache <- file.path(tempdir(), 'build')
Rcpp::sourceCpp(file.path(here, 'v5r_base.cpp'), cacheDir = cache)
v <- strsplit(args[1], '[=:]')[[1]]
Rcpp::sourceCpp(file.path(here, v[2]), cacheDir = cache)
k_var <- get(v[3])
source(file.path(here, 'v5x_tables.R'))
C_Fexact <- stats:::C_Fexact
fx <- function(x) {
  for (ws in c(2e5, 2e6, 2e7, 2e8)) {
    p <- tryCatch(.Call(C_Fexact, x, c(-1, 100, 0), ws, 30L),
      error = function(e) NA)
    if (!is.na(p)) return(c(p = p, ws = ws))
  }
  c(p = NA, ws = NA)
}
specs <- list(list('free', 7, 6, 32), list('free', 8, 5, 34),
  list('free', 6, 6, 40), list('tied', 7, 6, 6), list('tied', 8, 5, 6),
  list('tied', 6, 7, 7), list('free', 6, 6, 60), list('free', 7, 7, 50),
  list('free', 5, 5, 90), list('tied', 6, 6, 9))
set.seed(20261125L)
med5 <- function(g) median(replicate(5, system.time(g())[['elapsed']]))
res <- list()
for (s in specs) for (r in 1:2) {
  repeat {
    x <- if (s[[1]] == 'tied') rand_tied(s[[2]], s[[3]], s[[4]]) else
      rand_free(s[[2]], s[[3]], s[[4]])
    if (all(colSums(x) > 0) && all(rowSums(x) > 0)) break
  }
  f <- fx(x)
  ref <- if (is.na(f[['p']])) sweep(x) else f[['p']]
  pb <- v5r_base(x); pv <- k_var(x)
  stopifnot(abs(pb - ref) < 1e-10, abs(pv - ref) < 1e-10)
  res[[length(res) + 1L]] <- data.frame(spec = paste(unlist(s),
    collapse = '_'), n = sum(x), fexact_failed = is.na(f[['p']]),
    p = ref, rel_var_base = abs(pv - pb) / pb,
    s_fexact = if (is.na(f[['ws']])) NA else med5(function()
      .Call(C_Fexact, x, c(-1, 100, 0), f[['ws']], 30L)),
    s_base = med5(function() v5r_base(x)), s_var = med5(function() k_var(x)))
}
res <- do.call(rbind, res)
write.csv(res, file.path(out, sprintf('v5r_heavy_%s.csv', v[1])),
  row.names = FALSE)
print(res, digits = 3, row.names = FALSE)
h <- res[res$s_base >= 0.01, ]
cat(sprintf('tables with base >= 10 ms: %d; variant / base median %.2f, range %.2f to %.2f; max rel p diff %.1e\n',
  nrow(h), median(h$s_var / h$s_base), min(h$s_var / h$s_base),
  max(h$s_var / h$s_base), max(res$rel_var_base)))

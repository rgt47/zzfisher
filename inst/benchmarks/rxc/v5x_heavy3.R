## net_only (src/rxc_net_only.cpp) against net_tree
## (src/rxc_net_tree.cpp) and raw FEXACT on the larger tables of
## v5x_heavy.R (same seed and specifications), all three timed in one
## run. Both kernels are compiled from src/ here with sourceCpp.
## (The first run of 2026-12-17 compiled v5x_lean.cpp and
## v5x_cand3.cpp, which predate the C++ review of
## docs/rxc_net_bound2_cpp_review_2026-11-24.md and differ from the
## src/ files; it was replaced on 2026-12-18.) For each table the three routines are timed in a random order,
## five times each, and the median is kept. Reference p: the exact
## network kernel (.rxc_net_exact_cpp), or net_only where that kernel
## exceeds its storage limit (column ref_by). A table counts as failed for
## FEXACT if it stops with an error or returns a wrong p-value.
##
## Added 2026-12-17 for paper 08, which reports
## the ratio net_tree / net_only on these tables.
##
## usage: [ZZFISHER_LIB=<lib>] Rscript v5x_heavy3.R
## Output (folder $ZZFISHER_BENCH_OUT, default results/ here): v5x_heavy3.csv
here <- dirname(normalizePath(sub('--file=', '',
  grep('--file=', commandArgs(FALSE), value = TRUE))))
out <- Sys.getenv('ZZFISHER_BENCH_OUT', file.path(here, 'results'))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
o2 <- Sys.getenv('ZZFISHER_LIB', .libPaths()[1])
sweep <- get('.rxc_net_exact_cpp',
  asNamespace(loadNamespace('zzfisher', lib.loc = o2)))
Sys.setenv(PKG_CXXFLAGS = '-O2')
cache <- file.path(tempdir(), 'build')
src <- file.path(here, '..', '..', '..', 'src')   # package source tree
Rcpp::sourceCpp(file.path(src, 'rxc_net_only.cpp'), cacheDir = cache)
Rcpp::sourceCpp(file.path(src, 'rxc_net_tree.cpp'), cacheDir = cache)
netonly <- function(x) .rxc_net_only_cpp(x)
nettree <- function(x) .rxc_net_tree_cpp(x)
source(file.path(here, 'v5x_tables.R'))
C_Fexact <- stats:::C_Fexact
source(file.path(here, 'fexact_status.R'))
specs <- list(list('free', 7, 6, 32), list('free', 8, 5, 34),
  list('free', 6, 6, 40), list('tied', 7, 6, 6), list('tied', 8, 5, 6),
  list('tied', 6, 7, 7), list('free', 6, 6, 60), list('free', 7, 7, 50),
  list('free', 5, 5, 90), list('tied', 6, 6, 9))
set.seed(20261125L)
tables <- list()
for (s in specs) for (r in 1:2) {
  repeat {
    x <- if (s[[1]] == 'tied') rand_tied(s[[2]], s[[3]], s[[4]]) else
      rand_free(s[[2]], s[[3]], s[[4]])
    if (all(colSums(x) > 0) && all(rowSums(x) > 0)) break
  }
  tables[[length(tables) + 1L]] <- list(spec = paste(unlist(s),
    collapse = '_'), x = x)
}
# The order of timing is drawn after the tables, so the tables are the
# same as in v5x_heavy.R.
set.seed(20261217L)
el <- function(g) system.time(g())[['elapsed']]
res <- list()
for (tb in tables) {
  x <- tb$x
  ref <- tryCatch(sweep(x), error = function(e) NA)
  ref_by <- if (is.na(ref)) 'net_only' else 'net_exact'
  if (is.na(ref)) ref <- netonly(x)
  f <- fexact_status(x, ref)
  p_net <- netonly(x); p_nt <- nettree(x)
  stopifnot(abs(p_net - ref) < 1e-10, abs(p_nt - ref) < 1e-10)
  rt <- list(
    fexact = if (is.na(f$ws)) NULL else
      function() .Call(C_Fexact, x, c(-1, 100, 0), f$ws, 30L),
    netonly = function() netonly(x),
    nettree = function() nettree(x))
  rt <- rt[!vapply(rt, is.null, logical(1))]
  tm <- setNames(vector('list', length(rt)), names(rt))
  for (rep in 1:5) for (k in sample(names(rt)))
    tm[[k]] <- c(tm[[k]], el(rt[[k]]))
  res[[length(res) + 1L]] <- data.frame(spec = tb$spec, n = sum(x),
    fexact_failed = is.na(f$ws), fexact_wrong = f$wrong, p_fexact = f$p,
    p = ref, ref_by = ref_by,
    rel_nt_net = abs(p_nt - p_net) / p_net,
    s_fexact = if (is.null(tm$fexact)) NA else median(tm$fexact),
    s_netonly = median(tm$netonly), s_nettree = median(tm$nettree))
}
res <- do.call(rbind, res)
write.csv(res, file.path(out, 'v5x_heavy3.csv'), row.names = FALSE)
print(res, digits = 3, row.names = FALSE)
h <- res[res$s_nettree >= 0.01, ]
cat(sprintf('tables with net_tree >= 10 ms: %d; net_only / net_tree median %.2f, range %.2f to %.2f\n',
  nrow(h), median(h$s_netonly / h$s_nettree),
  min(h$s_netonly / h$s_nettree), max(h$s_netonly / h$s_nettree)))

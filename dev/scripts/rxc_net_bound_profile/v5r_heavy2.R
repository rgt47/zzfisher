## Several v5r variants against the unchanged kernel (v5r_base.cpp) on
## heavier tables drawn from the specifications of v5_heavy.R (the draws
## differ from that script's, because the routine order is randomized
## with the same generator), without FEXACT: each
## routine is run 7 times per table, interleaved, and the median taken.
## Tables on which the base takes under 5 ms are dropped.
##
## usage: Rscript v5r_heavy2.R <tag> <name=file.cpp:export> ...
## Output: analysis/data/derived_data/rxc_net_bound_profile/
##   v5r_heavy2_<tag>.csv
args <- commandArgs(TRUE)
here <- dirname(normalizePath(sub('--file=', '',
  grep('--file=', commandArgs(FALSE), value = TRUE))))
out <- file.path(here, '..', '..', 'data', 'derived_data',
  'rxc_net_bound_profile')
Sys.setenv(PKG_CXXFLAGS = '-O2')
cache <- file.path(tempdir(), 'build')
Rcpp::sourceCpp(file.path(here, 'v5r_base.cpp'), cacheDir = cache)
kern <- list(base = v5r_base)
for (v in strsplit(args[-1], '[=:]')) {
  Rcpp::sourceCpp(file.path(here, v[2]), cacheDir = cache)
  kern[[v[1]]] <- get(v[3])
}
source(file.path(here, 'v5x_tables.R'))
specs <- list(list('free', 7, 6, 32), list('free', 8, 5, 34),
  list('free', 6, 6, 40), list('tied', 7, 6, 6), list('tied', 8, 5, 6),
  list('tied', 6, 7, 7), list('free', 6, 6, 60), list('free', 7, 7, 50),
  list('free', 5, 5, 90), list('tied', 6, 6, 9))
set.seed(20261125L)
res <- list()
for (s in specs) for (r in 1:2) {
  repeat {
    x <- if (s[[1]] == 'tied') rand_tied(s[[2]], s[[3]], s[[4]]) else
      rand_free(s[[2]], s[[3]], s[[4]])
    if (all(colSums(x) > 0) && all(rowSums(x) > 0)) break
  }
  p0 <- kern$base(x)
  if (system.time(kern$base(x))[['elapsed']] < 0.005) next
  tm <- matrix(NA, 7, length(kern), dimnames = list(NULL, names(kern)))
  for (i in 1:7) for (k in sample(names(kern))) {
    tm[i, k] <- system.time(pk <- kern[[k]](x))[['elapsed']]
    stopifnot(abs(pk - p0) <= 1e-9 * p0)
  }
  res[[length(res) + 1L]] <- data.frame(spec = paste(unlist(s),
    collapse = '_'), n = sum(x), t(apply(tm, 2, median)))
}
res <- do.call(rbind, res)
write.csv(res, file.path(out, sprintf('v5r_heavy2_%s.csv', args[1])),
  row.names = FALSE)
k <- setdiff(names(kern), 'base')
print(cbind(res[c('spec', 'n', 'base')], round(res[k] / res$base, 3)),
  row.names = FALSE)
cat('median ratio to base:', paste(k, round(sapply(k, function(v)
  median(res[[v]] / res$base)), 3)), '\n')

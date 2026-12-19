## Phase A of docs/nettree_tree_review_plan_2026-12-18.md: noise-free
## counters. (1) nettree_count.cpp under the four switch settings: what
## each tree step removes, alone and with the other (interaction);
## all-dropped transitions (ceiling of I3); repeated backward-pass
## cells (ceiling of I5). (2) The version-4 exact-extremes oracle by
## columns left (ceiling of I1 and I4), each table in a child process
## with a time limit.
## usage: Rscript phaseA_counts.R (writes to derived_data/rxc_net_bound_profile)
outdir <- file.path('<workspace>/analysis/data/derived_data/rxc_net_bound_profile')
here <- '<workspace>/analysis/scripts/rxc_net_bound_profile'
ab <- here
Sys.setenv(PKG_CXXFLAGS = '-O2')
cache <- file.path(tempdir(), 'build')
Rcpp::sourceCpp(file.path(ab, 'nettree_count.cpp'), cacheDir = cache)
source(file.path(here, 'v5x_tables.R'))

specs <- list(list('free', 7, 6, 32), list('free', 8, 5, 34),
  list('free', 6, 6, 40), list('tied', 7, 6, 6), list('tied', 8, 5, 6),
  list('tied', 6, 7, 7), list('free', 6, 6, 60), list('free', 7, 7, 50),
  list('free', 5, 5, 90), list('tied', 6, 6, 9))
set.seed(20261125L)
heavy <- list()
for (s in specs) for (r in 1:2) {
  repeat {
    x <- if (s[[1]] == 'tied') rand_tied(s[[2]], s[[3]], s[[4]]) else
      rand_free(s[[2]], s[[3]], s[[4]])
    if (all(colSums(x) > 0) && all(rowSums(x) > 0)) break
  }
  heavy[[paste0('heavy_', paste(unlist(s), collapse = '_'), '_', r)]] <- x
}
real <- list(
  real_pathologist = matrix(c(22, 2, 2, 0, 0, 5, 7, 14, 0, 0,
    0, 2, 36, 0, 0, 0, 1, 14, 7, 0, 0, 0, 3, 0, 3), 5, byrow = TRUE),
  real_cars93 = unclass(table(MASS::Cars93$Type, MASS::Cars93$Cylinders)),
  real_mammograms = matrix(c(34, 10, 2, 0, 6, 8, 8, 2, 2, 5, 4, 12,
    0, 1, 2, 14), 4, byrow = TRUE),
  real_sexfun = matrix(c(7, 7, 2, 3, 2, 8, 3, 7, 1, 5, 4, 9,
    2, 8, 9, 14), 4, byrow = TRUE))
real$real_cars93 <- real$real_cars93[, colSums(real$real_cars93) > 0]
cls <- prof[grepl('^mp_', names(prof))]
all <- c(cls, grid, wide, heavy, real)
set_of <- c(rep('classical', length(cls)), rep('grid', length(grid)),
  rep('wide', length(wide)), rep('heavy', length(heavy)),
  rep('real', length(real)))

cfg <- list(both = c(TRUE, TRUE), nosettle = c(FALSE, TRUE),
  nofinish = c(TRUE, FALSE), none = c(FALSE, FALSE))
rows <- list()
for (t in seq_along(all)) {
  x <- as_int(all[[t]])
  for (k in names(cfg)) {
    r <- nettree_count(x, cfg[[k]][1], cfg[[k]][2])
    rows[[length(rows) + 1]] <- data.frame(set = set_of[t],
      table = names(all)[t], m = nrow(x), c = ncol(x), n = sum(x),
      short = min(dim(x)), config = k, as.data.frame(r))
  }
}
cnt <- do.call(rbind, rows)
p_both <- cnt$p[cnt$config == 'both']
stopifnot(all(abs(cnt$p - rep(p_both, each = 4)) / rep(p_both, each = 4) < 1e-12))
write.csv(cnt, file.path(outdir, 'phaseA_counts.csv'), row.names = FALSE)
cat('counters done\n')

## Oracle (version 4) by columns left; not on the grid (done before,
## counts_tables.csv covers the profiling tables).
orc <- list()
for (t in which(set_of != 'grid')) {
  x <- as_int(all[[t]])
  r <- tryCatch(callr::r(function(x, here, cache) {
    Sys.setenv(PKG_CXXFLAGS = '-O2')
    Rcpp::sourceCpp(file.path(here, 'v4_count.cpp'), cacheDir = cache)
    v4_count(x, TRUE)
  }, list(x = x, here = here, cache = cache), timeout = 300),
    error = function(e) NULL)
  if (is.null(r)) {
    cat('oracle timeout:', names(all)[t], '\n')
    next
  }
  L <- r$layers
  orc[[names(all)[t]]] <- data.frame(set = set_of[t], table = names(all)[t],
    p = r$p, cols_left = r$c - L$layer, carry = L$carry,
    carry_xboth = L$carry_xboth, trans_carry = L$trans_carry,
    trans_carry_xboth = L$trans_carry_xboth, built = L$built)
}
write.csv(do.call(rbind, orc), file.path(outdir, 'phaseA_oracle.csv'),
  row.names = FALSE)
cat('oracle done\n')

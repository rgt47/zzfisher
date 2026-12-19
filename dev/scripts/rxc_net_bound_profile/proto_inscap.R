## Phase D: the length cap on short-run insertion (nettree_proto.cpp,
## ins_max), swept on the tables where insertion matters in
## proto_time.csv (the 2 x 18 table, where it costs 7 times, and the
## tables where removing it costs most). Median of 3 timed solves in
## one process, caps in random order within each repeat.
## Output: derived_data/rxc_net_bound_profile/proto_inscap.csv
here <- dirname(normalizePath(sub('--file=', '',
  grep('--file=', commandArgs(FALSE), value = TRUE))))
out <- file.path(here, '..', '..', 'data', 'derived_data',
  'rxc_net_bound_profile')
Sys.setenv(PKG_CXXFLAGS = '-O2')
Rcpp::sourceCpp(file.path(here, 'nettree_proto.cpp'),
  cacheDir = file.path(tempdir(), 'build'))
source(file.path(here, 'v5x_tables.R'))
set.seed(20261125L)
specs <- list(list('free', 6, 6, 60), list('free', 5, 5, 90))
tabs <- list()
## Regenerate exactly as proto_time.R does: all ten specs in order.
all_specs <- list(list('free', 7, 6, 32), list('free', 8, 5, 34),
  list('free', 6, 6, 40), list('tied', 7, 6, 6), list('tied', 8, 5, 6),
  list('tied', 6, 7, 7), list('free', 6, 6, 60), list('free', 7, 7, 50),
  list('free', 5, 5, 90), list('tied', 6, 6, 9))
for (s in all_specs) for (r in 1:2) {
  repeat {
    x <- if (s[[1]] == 'tied') rand_tied(s[[2]], s[[3]], s[[4]]) else
      rand_free(s[[2]], s[[3]], s[[4]])
    if (all(colSums(x) > 0) && all(rowSums(x) > 0)) break
  }
  tabs[[paste0('heavy_', paste(unlist(s), collapse = '_'), '_', r)]] <- x
}
tabs <- tabs[c('heavy_free_6_6_60_2', 'heavy_free_5_5_90_1',
  'heavy_free_5_5_90_2')]
tabs$real_pathologist <- matrix(c(22, 2, 2, 0, 0, 5, 7, 14, 0, 0,
  0, 2, 36, 0, 0, 0, 1, 14, 7, 0, 0, 0, 3, 0, 3), 5, byrow = TRUE)
tabs$real_mammograms <- matrix(c(34, 10, 2, 0, 6, 8, 8, 2, 2, 5, 4, 12,
  0, 1, 2, 14), 4, byrow = TRUE)
tabs$rm06_2x18 <- rbind(
  c(8, 6, 3, 8, 4, 6, 5, 3, 4, 3, 3, 5, 4, 3, 6, 3, 5, 7),
  c(5, 7, 10, 4, 8, 6, 5, 5, 13, 14, 14, 10, 14, 15, 13, 15, 13, 6))
stopifnot(sum(tabs$real_pathologist) == 118, sum(tabs$real_mammograms) == 110)
caps <- c(-1L, 0L, 8L, 32L, 128L, 512L, 2048L)
set.seed(20261218L)
res <- list()
for (nm in names(tabs)) {
  x <- as_int(tabs[[nm]])
  tm <- matrix(NA, 3, length(caps)); p <- numeric(length(caps))
  for (r in 1:3) for (j in sample(length(caps))) {
    tm[r, j] <- system.time(p[j] <- nettree_proto(x, caps[j]))[['elapsed']]
  }
  stopifnot(max(abs(p - p[1]) / p[1]) < 1e-9)
  res[[nm]] <- data.frame(table = nm, cap = caps, seconds = apply(tm, 2, median), p = p)
  cat(nm, sprintf('%s=%.3f', caps, apply(tm, 2, median)), '\n')
}
write.csv(do.call(rbind, res), file.path(out, 'proto_inscap.csv'), row.names = FALSE)

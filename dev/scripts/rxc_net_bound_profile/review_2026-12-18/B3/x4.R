source('<scratch>/review_B3/tabs.R')
heavy_specs <- list(list('free', 6, 6, 40), list('free', 5, 5, 90), list('tied', 6, 6, 9))
set.seed(11L)
hv <- list()
for (s in heavy_specs) { repeat { x <- if (s[[1]] == 'tied') rand_tied(s[[2]], s[[3]], s[[4]]) else rand_free(s[[2]], s[[3]], s[[4]]); if (all(colSums(x) > 0) && all(rowSums(x) > 0)) break }
  hv[[paste(unlist(s), collapse = '_')]] <- x }
all <- c(real, cls[c(2, 5, 6)], hv)
for (nm in names(all)) {
  x <- as_int(all[[nm]])
  tm <- system.time(a <- b3_probe(x))[['elapsed']]
  L <- a$layers
  tot <- a$dfs + a$dfs_leafrows
  lgC <- log2(max(2, sum(L$classes[nrow(L) - 1]) / max(1, L$reached[nrow(L) - 1])))
  cat(sprintf('%-18s %dx%d t=%.2fs fill nodes %.3g carried %.3g | finish visits %.3g, under depth m-3: %.3g (%.0f%%); expanded there %g on %g distinct (revisit %.1f), undecided classes per visit %.1f, table entries to build %.3g\n',
    nm, nrow(x), ncol(x), tm, sum(L$nodes), sum(L$carried), tot, a$layers$c3[1], 100 * a$layers$c3[1] / tot, a$layers$v3[1], a$layers$d3[1], a$layers$v3[1] / max(1, a$layers$d3[1]), a$layers$u3[1] / max(1, a$layers$v3[1]), a$layers$b3[1]))
  if (nm == 'real_cars93') { f <- b3_probe(x, TRUE, TRUE, 0L, 1L); cat('   cars93 rows reversed: finish visits', f$dfs + f$dfs_leafrows, '\n') }
}

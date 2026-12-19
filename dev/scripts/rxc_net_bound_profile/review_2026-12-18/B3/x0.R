source('<scratch>/review_B3/tabs.R')
cat(length(grid), length(wide), length(cls), '\n')
all <- c(cls, real, grid[1:40], wide)
bad <- 0
for (nm in names(all)) {
  x <- as_int(all[[nm]])
  t0 <- system.time(r <- b3_probe(x))[['elapsed']]
  p0 <- r$p
  nc <- nrow(r$layers)
  ps <- c(b3_probe(x, TRUE, TRUE, 1L)$p, b3_probe(x, TRUE, FALSE, 1L)$p,
    b3_probe(x, FALSE, FALSE, 1L)$p, b3_probe(x, TRUE, TRUE, 0L, 1L)$p,
    b3_probe(x, TRUE, TRUE, 1L, 0L, (nc - 1):0)$p,
    b3_probe(x, TRUE, FALSE, 0L, 0L, (nc - 1):0)$p)
  rel <- max(abs(ps - p0) / p0)
  if (rel > 1e-10) { bad <- bad + 1; cat('BAD', nm, rel, '\n') }
  if (t0 > 0.5) cat('slow', nm, t0, '\n')
}
cat('bad:', bad, 'of', length(all), '\n')
ft <- sapply(all[1:20], function(x) fisher.test(x, workspace = 2e7)$p.value)
pp <- sapply(all[1:20], function(x) b3_probe(as_int(x), TRUE, TRUE, 1L, 1L)$p)
cat('max abs diff vs fisher.test:', max(abs(ft - pp)), '\n')

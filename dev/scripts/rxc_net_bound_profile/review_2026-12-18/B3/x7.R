source('<scratch>/review_B3/tabs.R')
Rcpp::sourceCpp('<scratch>/review_B3/b3_orient.cpp',
  cacheDir = '<scratch>/review_B3/build')
o <- read.csv('<scratch>/review_B3/x6_orient.csv')
all <- c(cls, grid, wide)
pick <- o$table[o$set == 'mp' | (o$set == 'grid' & o$m >= 4) | o$table == 'wide_2x12_2']
tm <- function(f) { n <- 1; repeat { t <- system.time(for (i in seq_len(n)) f())[['elapsed']]; if (t > 0.03 || n >= 2e4) return(t / n); n <- n * 4 } }
res <- list()
for (nm in pick) {
  x <- as_int(all[[nm]])
  p0 <- b3_orient(x); p1 <- b3_orient(x, TRUE); stopifnot(abs(p0 - p1) / p0 < 1e-10)
  if (o$r[o$table == nm] > 20) next
  a <- min(tm(function() b3_orient(x)), tm(function() b3_orient(x)))
  b <- min(tm(function() b3_orient(x, TRUE)), tm(function() b3_orient(x, TRUE)))
  res[[nm]] <- data.frame(table = nm, m = o$m[o$table == nm], c = o$c[o$table == nm], us = 1e6 * a, us_swap = 1e6 * b, time_ratio = b / a, work_ratio = o$r[o$table == nm],
    short_tied = o$short_tied[o$table == nm], long_tied = o$long_tied[o$table == nm])
}
res <- do.call(rbind, res)
write.csv(res, '<scratch>/review_B3/x7_orient_time.csv', row.names = FALSE)
print(res[grepl('^mp|wide', res$table), ], row.names = FALSE, digits = 3)
g <- res[!grepl('^mp|wide', res$table), ]
cat('grid tables with shorter side >= 4, non-square: n', nrow(g), '\n')
cat('time ratio (longer side as state / NetTree): median', median(g$time_ratio), 'range', range(g$time_ratio), '\n')
print(round(tapply(g$time_ratio, list(paste(g$m, g$c, sep = 'x'), long_tied = g$long_tied), median), 2))
print(table(paste(g$m, g$c, sep = 'x'), long_tied = g$long_tied))
cat('correlation of log time ratio and log work ratio:', cor(log(res$time_ratio), log(res$work_ratio)), '\n')
cat('total time, grid subset: as is', sum(g$us), 'swapped', sum(g$us_swap), 'best of two', sum(pmin(g$us, g$us_swap)), '\n')

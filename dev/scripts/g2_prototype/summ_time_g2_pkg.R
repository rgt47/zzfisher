# Summary of time_g2_pkg.csv (paper G, step 3) by time band and set.
d <- read.csv('analysis/data/derived_data/g2_prototype/time_g2_pkg.csv')
band <- cut(d$g2, c(0, 1e-4, 1e-3, 1e-2, Inf),
  labels = c('<0.1 ms', '0.1-1 ms', '1-10 ms', '>10 ms'))
f <- function(x) round(c(n = nrow(x),
  vt_over_g2 = median(x$g2_vt / x$g2),
  g2_over_fisher = median(x$g2 / x$fisher),
  g2_over_v5 = median(x$g2 / x$v5),
  g2_over_fexact = median(x$g2 / x$fexact),
  g2_beats_fexact = sum(x$g2 < x$fexact)), 2)
cat('by time band of g2:\n')
print(t(sapply(split(d, band, drop = TRUE), f)))
cat('\nby table set:\n')
print(t(sapply(split(d, d$set), f)))
cat('\nall:\n')
print(f(d))
cat('\nlongest g2 time (ms):', round(max(d$g2) * 1e3, 1), '\n')

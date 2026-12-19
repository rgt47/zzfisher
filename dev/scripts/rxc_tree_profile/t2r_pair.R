## Paired ratios between two kernels of a t2r_time_<tag>.csv, by size.
## usage: Rscript t2r_pair.R <tag> <reference> <kernel> [<kernel> ...]
args <- commandArgs(TRUE)
here <- dirname(normalizePath(sub('--file=', '', grep('--file=',
  commandArgs(FALSE), value = TRUE))))
d <- read.csv(file.path(here, '..', '..', 'data', 'derived_data',
  'rxc_tree_profile', sprintf('t2r_time_%s.csv', args[1])))
d$sz <- factor(d$size, c('3x3', '3x4', '3x5', '4x4', '4x5', '4x6', '5x5'))
for (k in args[-(1:2)]) {
  cat(sprintf('\n== %s / %s\n', k, args[2]))
  r <- d[[k]] / d[[args[2]]]
  print(t(sapply(split(r, d$sz, drop = TRUE), function(x) round(c(
    n = length(x), median = median(x), best = min(x), worst = max(x),
    slower_5pct = sum(x > 1.05), faster_5pct = sum(x < 0.95)), 2))))
}

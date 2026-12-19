## Compact summary of a t2r_time_<tag>.csv: per size (sets pooled), for
## each kernel the median time relative to the base, to FEXACT and to
## version 5, and the number of tables on which it is the fastest.
## usage: Rscript t2r_summ.R <tag> [bysets]
args <- commandArgs(TRUE)
here <- dirname(normalizePath(sub('--file=', '', grep('--file=',
  commandArgs(FALSE), value = TRUE))))
d <- read.csv(file.path(here, '..', '..', 'data', 'derived_data',
  'rxc_tree_profile', sprintf('t2r_time_%s.csv', args[1])))
ks <- setdiff(names(d), c('table', 'set', 'm', 'c', 'n', 'size', 'fexact', 'v5'))
d$sz <- factor(d$size, c('3x3', '3x4', '3x5', '4x4', '4x5', '4x6', '5x5'))
grp <- if (length(args) > 1) interaction(d$set, d$sz, drop = TRUE) else d$sz
md <- function(x) round(median(x), 2)
for (k in ks) {
  cat(sprintf('\n== %s\n', k))
  print(t(sapply(split(d, grp), function(g) c(n = nrow(g),
    vs_base = md(g[[k]] / g$base), worst = round(max(g[[k]] / g$base), 2),
    vs_fx = md(g[[k]] / g$fexact), vs_v5 = md(g[[k]] / g$v5),
    beats_fx = sum(g[[k]] < g$fexact), beats_v5 = sum(g[[k]] < g$v5),
    fastest = sum(g[[k]] < pmin(g$fexact, g$v5))))))
}

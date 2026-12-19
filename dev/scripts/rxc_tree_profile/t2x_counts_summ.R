## Summary of t2x_counts.csv: where the work is, by table size.
## usage: Rscript t2x_counts_summ.R
here <- dirname(normalizePath(sub('--file=', '', grep('--file=',
  commandArgs(FALSE), value = TRUE))))
d <- read.csv(file.path(here, '..', '..', 'data', 'derived_data',
  'rxc_tree_profile', 't2x_counts.csv'))
d$sz <- factor(d$size, c('3x3', '3x4', '3x5', '4x4', '4x5', '4x6', '5x5'))
md <- function(x) signif(median(x, na.rm = TRUE), 3)
tab <- t(sapply(split(d, d$sz), function(g) c(n = nrow(g),
  us = md(g$us), us_fx = md(g$us_fx), us_v5 = md(g$us_v5),
  nodes = md(g$nodes), children = md(g$children),
  lastcol = md(g$lastcol), builds = md(g$builds),
  hit = round(sum(g$memo_hits) / sum(g$lastcol), 2),
  lc_decided = round(sum(g$lc_allS + g$lc_allU) / sum(g$lastcol), 2),
  dfs_children = md(g$dfs_children),
  dfs_share = round(sum(g$dfs_children) /
    sum(g$dfs_children + g$children), 2),
  above_share = round(sum(g$nodes_above) / sum(g$nodes), 2))))
print(tab)
cat('\nshare of children by outcome (all tables of a size pooled)\n')
oc <- c('prefix_S', 'leaf_U', 'wf_S', 'u2_S', 'bulk_U', 'descents')
print(round(t(sapply(split(d, d$sz), function(g)
  colSums(g[oc]) / sum(g$children))), 3))
cat('\nu2 tried / succeeded per child\n')
print(round(t(sapply(split(d, d$sz), function(g) c(
  tried = sum(g$u2_try) / sum(g$children),
  ok = sum(g$u2_S) / max(1, sum(g$u2_try))))), 3))

## Work counters of the unchanged tree kernel (t2x_count.cpp) on the
## small and mid tables of the grid and sparse sets, with the paired
## time of t2x_time_base0.csv where available.
##
## usage: Rscript t2x_counts.R
## Output: derived_data/rxc_tree_profile/t2x_counts.csv
source(file.path(dirname(normalizePath(sub('--file=', '', grep('--file=',
  commandArgs(FALSE), value = TRUE)))), 't2x_common.R'))
build(file.path(here, 't2x_count.cpp'))
tabs <- c(grid = keep(grid, c('small', 'mid')), sparse = sparse)
res <- list()
for (nm in names(tabs)) {
  x <- as_int(tabs[[nm]])
  r <- t2x_count(x)
  stopifnot(abs(r$p - k_base(x)) < 1e-13)
  bc <- r$bycol
  res[[nm]] <- data.frame(table = nm, set = sub('\\..*', '', nm),
    size = size_of(x), n = sum(x), km = r$m, kc = r$c, t(r$counts),
    nodes_lastfree2 = if (r$c >= 3) bc[r$c - 2] else 0,
    nodes_above = if (r$c >= 4) sum(bc[seq_len(r$c - 3)]) else 0)
}
res <- do.call(rbind, res); rownames(res) <- NULL
tm <- read.csv(file.path(out, 't2x_time_base0.csv'))
res$us <- tm$base[match(res$table, tm$table)]
res$us_fx <- tm$fexact[match(res$table, tm$table)]
res$us_v5 <- tm$v5[match(res$table, tm$table)]
write.csv(res, file.path(out, 't2x_counts.csv'), row.names = FALSE)
res$work <- res$nodes + res$lastcol + res$dfs_children
f <- function(d) round(c(n = nrow(d), us = median(d$us, na.rm = TRUE),
  nodes = median(d$nodes), children = median(d$children),
  lastcol = median(d$lastcol), builds = median(d$builds),
  hit_rate = sum(d$memo_hits) / max(1, sum(d$lastcol - d$lc_allS * 0)),
  dfs_children = median(d$dfs_children),
  ns_per_work = median(1e3 * d$us / d$work, na.rm = TRUE)), 2)
print(t(sapply(split(res, list(res$set, res$size), drop = TRUE), f)))

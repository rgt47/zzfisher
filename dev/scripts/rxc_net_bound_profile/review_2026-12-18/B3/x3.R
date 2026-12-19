source('<scratch>/review_B3/tabs.R')
res <- read.csv('<scratch>/review_B3/x2_order.csv')
g <- res[res$set == 'grid', ]
cat('grid backward cells distinct/total (pooled):', sum(g$cells_distinct) / sum(g$cells), '\n')
cat('grid backward cells / (cells + dfs) pooled:', sum(g$cells) / sum(g$cells + g$dfs), '\n')
tiedc <- sapply(grid, function(x) { x <- as_int(x); cs <- if (nrow(x) <= ncol(x)) colSums(x) else rowSums(x); any(duplicated(cs[cs > 0])) })
f <- g[!tiedc, ]
best <- pmin(f$work, f$work_dsc, f$work_big1) / f$work
cat('grid tables with untied stage totals:', nrow(f), '\n')
cat('best of 3 orders / ascending: median', median(best), 'q10', quantile(best, .1), 'min', min(best), ' share below 0.8:', mean(best < 0.8), '\n')
cat('ascending is best of 3 on share:', mean(best == 1), '\n')
cat('dsc/asc median', median(f$work_dsc / f$work), ' big1/asc median', median(f$work_big1 / f$work), '\n')

all <- c(real[c(1, 3, 4)], cls, grid)
set <- c(rep('real', 3), rep('mp', 6), rep('grid', length(grid)))
out <- list()
for (i in seq_along(all)) {
  x <- as_int(all[[i]])
  r <- list(both = b3_probe(x), nos = b3_probe(x, FALSE, TRUE), nof = b3_probe(x, TRUE, FALSE), none = b3_probe(x, FALSE, FALSE))
  nc <- nrow(r$both$layers)
  L <- function(z) z$layers
  pen <- nc - 1   # row of the second-to-last column
  out[[i]] <- data.frame(set = set[i], m = min(dim(x)), c = nc,
    # complete fills passed to classification (leaf - settled leaf), all layers
    cls_both = sum(L(r$both)$trans), cls_nos = sum(L(r$nos)$trans), cls_nof = sum(L(r$nof)$trans), cls_none = sum(L(r$none)$trans),
    # same, second-to-last column only
    pen_nof = L(r$nof)$trans[pen], pen_none = L(r$none)$trans[pen],
    nodes_pen_nof = L(r$nof)$nodes[pen], nodes_pen_none = L(r$none)$nodes[pen],
    nodes_up_both = sum(L(r$both)$nodes), nodes_up_nos = sum(L(r$nos)$nodes),
    dfs_both = r$both$dfs + r$both$dfs_leafrows,
    built_both = r$both$built, built_nos = r$nos$built, built_nof = r$nof$built, built_none = r$none$built,
    states_pen = L(r$both)$reached[pen], classes_pen = L(r$both)$classes[pen], cells = r$both$cells)
}
o <- do.call(rbind, out)
write.csv(o, '<scratch>/review_B3/x3_interact.csv', row.names = FALSE)
for (s in c('grid', 'mp', 'real')) { d <- o[o$set == s, ]
  cat(sprintf('\n%s (n=%d), pooled sums\n', s, nrow(d)))
  cat(sprintf(' complete fills classified: both %g, settle off %g, finish off %g, none %g\n', sum(d$cls_both), sum(d$cls_nos), sum(d$cls_nof), sum(d$cls_none)))
  cat(sprintf(' second-to-last column, finish off: fills classified with settlement %g, without %g (ratio %.2f); fill nodes %g vs %g\n',
    sum(d$pen_nof), sum(d$pen_none), sum(d$pen_nof) / sum(d$pen_none), sum(d$nodes_pen_nof), sum(d$nodes_pen_none)))
  cat(sprintf(' share of all classified fills (none) that lie in the second-to-last column: %.2f\n', sum(d$pen_none) / sum(d$cls_none)))
  cat(sprintf(' upper columns fill nodes: settlement on %g, off %g (ratio %.2f)\n', sum(d$nodes_up_both), sum(d$nodes_up_nos), sum(d$nodes_up_both) / sum(d$nodes_up_nos)))
  cat(sprintf(' finish: dfs+leaf visits %g for the column whose fills number %g (none) / %g (settled)\n', sum(d$dfs_both), sum(d$nodes_pen_none), sum(d$nodes_pen_nof)))
  cat(sprintf(' states built: both %g, nos %g, nof %g, none %g\n', sum(d$built_both), sum(d$built_nos), sum(d$built_nof), sum(d$built_none)))
}
g <- o[o$set == 'grid', ]
cat('\ngrid by m: finish visits per state, backward cells per state, classes per state at finish\n')
print(round(rbind(visits = tapply(g$dfs_both, g$m, sum) / tapply(g$states_pen, g$m, sum),
  cells = tapply(g$cells, g$m, sum) / tapply(g$states_pen, g$m, sum),
  classes = tapply(g$classes_pen, g$m, sum) / tapply(g$states_pen, g$m, sum)), 1))

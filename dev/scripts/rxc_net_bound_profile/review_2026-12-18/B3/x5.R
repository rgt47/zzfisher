source('<scratch>/review_B3/tabs.R')
w <- function(r) sum(r$layers$nodes) + r$dfs + r$dfs_leafrows + sum(r$layers$carried) + r$cells
all <- c(real[c(1, 3, 4)], cls, grid, wide)
set <- c(rep('real', 3), rep('mp', 6), rep('grid', length(grid)), rep('wide', length(wide)))
o <- list()
for (i in seq_along(all)) {
  x <- as_int(all[[i]])
  a <- b3_probe(x); d <- b3_probe(x, TRUE, TRUE, 1L)
  sq <- nrow(x) == ncol(x)
  wt <- if (sq) w(b3_probe(t(x))) else NA
  rs <- sort(rowSums(x)); cs <- sort(colSums(x))
  o[[i]] <- data.frame(set = set[i], table = names(all)[i], m = min(dim(x)), sq = sq,
    nodes = sum(a$layers$nodes), drops = sum(d$layers$dleaf + d$layers$dgroup),
    nodes_d = sum(d$layers$nodes), trans = sum(a$layers$trans), nocarry = sum(a$layers$nocarry),
    all_drop = a$all_drop, fv = a$dfs + a$dfs_leafrows, tiedv = a$layers$tiedv[1],
    work = w(a), work_t = wt, tr = any(duplicated(rs)), tc = any(duplicated(cs)),
    maxr = max(rs), maxc = max(cs))
}
o <- do.call(rbind, o)
write.csv(o, '<scratch>/review_B3/x5.csv', row.names = FALSE)
for (s in unique(o$set)) { d <- o[o$set == s, ]
  cat(sprintf('%s n=%d: fill nodes %g, with drop test %g (%.4f); subtree drops %g; classified fills %g, of which all dropped %g, nothing carried %g (%.3f); finish visits %g, in states with a tied positive pair %g (%.2f)\n',
    s, nrow(d), sum(d$nodes), sum(d$nodes_d), sum(d$nodes_d) / sum(d$nodes), sum(d$drops), sum(d$trans), sum(d$all_drop), sum(d$nocarry), sum(d$nocarry) / sum(d$trans), sum(d$fv), sum(d$tiedv), sum(d$tiedv) / sum(d$fv))) }
cat('wide tables, nodes with drop / without, per table:\n'); print(round(o$nodes_d[o$set == 'wide'] / o$nodes[o$set == 'wide'], 3))
q <- o[o$sq & o$set %in% c('grid', 'real'), ]
r <- q$work_t / q$work
cat(sprintf('\nsquare tables n=%d: transposed / as given work: median %.2f, range %.2f to %.2f; best of two / as given: median %.2f, mean %.2f; share with gain over 20%%: %.2f\n',
  nrow(q), median(r), min(r), max(r), median(pmin(r, 1)), mean(pmin(r, 1)), mean(r < 0.8)))
u <- q[!(q$tr & q$tc) & (q$tr | q$tc | TRUE), ]
print(q[q$set == 'real', c('table', 'work', 'work_t')], row.names = FALSE)
cat('by ties (row side tied / col side tied): median transposed/as given\n')
print(round(tapply(r, list(rows_tied = q$tr, cols_tied = q$tc), median), 2)); print(table(q$tr, q$tc))
ut <- q[!q$tr & !q$tc, ]; ru <- ut$work_t / ut$work
cat('untied square: rule "state side = side with the smaller largest total" picks transposed when maxc < maxr; work ratio under rule: median', median(ifelse(ut$maxc < ut$maxr, ru, 1)), 'mean', mean(ifelse(ut$maxc < ut$maxr, ru, 1)), '; opposite rule: mean', mean(ifelse(ut$maxc > ut$maxr, ru, 1)), '; oracle mean', mean(pmin(ru, 1)), 'n', nrow(ut), '\n')

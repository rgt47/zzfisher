source('<scratch>/review_B3/tabs.R')
all <- c(real[c(1, 3, 4)], cls, grid, wide)
set <- c(rep('real', 3), rep('mp', 6), rep('grid', length(grid)), rep('wide', length(wide)))
res <- list()
for (i in seq_along(all)) {
  x <- as_int(all[[i]]); nm <- names(all)[i]
  a <- b3_probe(x); f <- b3_probe(x, TRUE, TRUE, 0L, 1L)
  nc <- nrow(a$layers)
  dsc <- b3_probe(x, TRUE, TRUE, 0L, 0L, (nc - 1):0)
  # largest two first? smallest last two: order = asc but two largest moved to front
  big1 <- b3_probe(x, TRUE, TRUE, 0L, 0L, c(nc - 1, seq_len(nc - 1) - 1))
  w <- function(r) sum(r$layers$nodes) + r$dfs + r$dfs_leafrows + sum(r$layers$carried) + r$cells
  res[[nm]] <- data.frame(set = set[i], table = nm, m = min(dim(x)), c = max(dim(x)),
    dfs = a$dfs + a$dfs_leafrows, dfs_rev = f$dfs + f$dfs_leafrows,
    nodes = sum(a$layers$nodes), nodes_dsc = sum(dsc$layers$nodes), nodes_big1 = sum(big1$layers$nodes),
    car = sum(a$layers$carried), car_dsc = sum(dsc$layers$carried), car_big1 = sum(big1$layers$carried),
    built = a$built, built_dsc = dsc$built, built_big1 = big1$built,
    fd = a$dfs + a$dfs_leafrows, fd_dsc = dsc$dfs + dsc$dfs_leafrows, fd_big1 = big1$dfs + big1$dfs_leafrows,
    work = w(a), work_dsc = w(dsc), work_big1 = w(big1), work_rev = w(f),
    cells = a$cells, cells_distinct = a$cells_distinct)
}
res <- do.call(rbind, res)
write.csv(res, '<scratch>/review_B3/x2_order.csv', row.names = FALSE)
q <- function(v) sprintf('%.2f [%.2f, %.2f]', median(v), min(v), max(v))
for (s in unique(res$set)) { d <- res[res$set == s, ]
  cat(sprintf('\n%s n=%d\n', s, nrow(d)))
  cat(' finish dfs, rows reversed / as is :', q(d$dfs_rev / pmax(d$dfs, 1)), '\n')
  cat(' work, rows reversed / as is       :', q(d$work_rev / d$work), '\n')
  cat(' fill nodes, cols descending / asc :', q(d$nodes_dsc / d$nodes), '\n')
  cat(' carried, cols descending / asc    :', q(d$car_dsc / pmax(d$car, 1)), '\n')
  cat(' work, cols descending / asc       :', q(d$work_dsc / d$work), '\n')
  cat(' work, largest col first / asc     :', q(d$work_big1 / d$work), '\n')
  cat(' backward cells distinct/total     :', q(d$cells_distinct / d$cells), '\n')
}
print(res[res$set %in% c('real', 'mp'), c('table', 'dfs', 'dfs_rev', 'work', 'work_rev', 'work_dsc', 'work_big1', 'car', 'car_dsc', 'car_big1')], row.names = FALSE)
g <- res[res$set == 'grid', ]
cat('grid by m: work_dsc/work, work_big1/work, work_rev/work medians\n')
print(round(rbind(dsc = tapply(g$work_dsc / g$work, g$m, median), big1 = tapply(g$work_big1 / g$work, g$m, median), rev = tapply(g$work_rev / g$work, g$m, median)), 2))

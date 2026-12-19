source('<scratch>/review_B3/tabs.R')
all <- c(real, cls)
for (nm in names(all)) {
  x <- as_int(all[[nm]])
  a <- b3_probe(x); d <- b3_probe(x, TRUE, TRUE, 1L)
  cat(sprintf('\n%s %dx%d n=%d p=%.3g\n', nm, nrow(x), ncol(x), sum(x), a$p))
  L <- a$layers; D <- d$layers
  print(data.frame(built = L$built, reached = L$reached, classes = L$classes,
    nodes = L$nodes, leaf = L$leaf, settled = L$sleaf + L$sgroup, trans = L$trans,
    nocarry = L$nocarry, D_built = D$built, D_nodes = D$nodes, D_trans = D$trans,
    D_drops = D$dleaf + D$dgroup))
  cat(sprintf('all_add %g all_drop %g mixed %g | dfs %g -> %g  cells %g distinct %g\n',
    a$all_add, a$all_drop, a$mixed, a$dfs, d$dfs, a$cells, a$cells_distinct))
}

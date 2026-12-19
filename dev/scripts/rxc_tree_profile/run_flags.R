here <- 'analysis/scripts/rxc_tree_profile'
source(file.path(here, 'tables.R'))
Rcpp::sourceCpp(file.path(here, 'rxc_flags.cpp'))
tabs <- c(mp[c('mp1', 'mp2', 'mp3', 'mp4')], rnd)
out <- lapply(names(tabs), function(nm) {
  d <- tabs[[nm]]; k <- rxc_flags(d); tm <- (nrow(d) - 1) * (ncol(d) - 1)
  lastcol <- seq((nrow(d) - 1) * (ncol(d) - 2) + 1, tm) + 1
  data.frame(tab = nm, desc = sum(k$desc), pureU = sum(k$pureU),
    pureS = sum(k$pureS), wasted = round((sum(k$pureU) + sum(k$pureS)) / sum(k$desc), 3),
    leaf_desc = k$desc[tm + 1], leaf_share = round(k$desc[tm + 1] / sum(k$desc), 3),
    nodes = sum(k$node), nodes_lastcol = sum(k$node[lastcol]),
    lastcol_share = round(sum(k$node[lastcol]) / sum(k$node), 3))
})
print(do.call(rbind, out), row.names = FALSE)
k <- rxc_flags(mp$mp3)
print(data.frame(t = seq_along(k$node) - 1, node = k$node, child = k$child,
  pfx = k$pfx, wf = k$wf, bulk = k$bulk, desc = k$desc, pureU = k$pureU,
  pureS = k$pureS)[-1, ], row.names = FALSE)
saveRDS(lapply(tabs, rxc_flags), file.path(here, 'flag_counts.rds'))

## Baseline time and outcome counts for tree-rxc on the fixed set.
here <- 'analysis/scripts/rxc_tree_profile'
source(file.path(here, 'tables.R'))
Sys.setenv(PKG_CXXFLAGS = '-O2 -g -fno-omit-frame-pointer')
Rcpp::sourceCpp(file.path(here, 'rxc_count.cpp'))
Rcpp::sourceCpp(file.path(here, 'rxc_plain.cpp'))

tabs <- c(mp[c('mp1', 'mp2', 'mp3', 'mp4')], rnd)
res <- lapply(names(tabs), function(nm) {
  d <- tabs[[nm]]
  t0 <- system.time(p <- rxc_plain(d))[['elapsed']]
  k <- rxc_count(d)
  ft <- system.time(pf <- fisher.test(d, workspace = 2e8)$p.value)[['elapsed']]
  stopifnot(abs(p - pf) < 1e-9, abs(k$p - p) < 1e-12)
  data.frame(tab = nm, m = nrow(d), c = ncol(d), n = sum(d), p = signif(p, 3),
    sec = t0, fisher_sec = ft, nodes = sum(k$node), children = sum(k$child),
    pfx = sum(k$pfx), wf = sum(k$wf), tail = sum(k$tail), bulk = sum(k$bulk),
    desc = sum(k$desc), leaf = k$leaf, leaf_in = k$leaf_in)
})
res <- do.call(rbind, res)
res$us_per_node <- round(1e6 * res$sec / (res$nodes + res$leaf), 3)
res$leaf_share <- round(res$leaf / (res$nodes + res$leaf), 3)
print(res, row.names = FALSE)
write.csv(res, file.path(here, 'baseline_counts.csv'), row.names = FALSE)
saveRDS(lapply(tabs, function(d) rxc_count(d)), file.path(here, 'depth_counts.rds'))

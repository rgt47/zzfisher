S <- '<scratch>'
Rcpp::sourceCpp(file.path(S, 'step4/build/pair_counts.cpp'))
source('<workspace>/analysis/scripts/rxc_tree_profile/tables.R')
dl <- readRDS(file.path(S, 'step4/orient_tabs.rds'))
tabs <- c(mp[c('mp2', 'mp3', 'mp4', 'mp5')], dl[!names(dl) %in% names(mp)])
res <- do.call(rbind, lapply(names(tabs), function(nm) {
  v <- pair_counts(tabs[[nm]])
  data.frame(tab = nm, base_nodes = v[['base_nodes']],
    sort_nodes_x = v[['sort_nodes']] / v[['base_nodes']],
    pair_nodes_x = v[['pair_nodes']] / v[['base_nodes']],
    sort_exp_x = v[['sort_exp']] / v[['base_exp']], pair_exp_x = v[['pair_exp']] / v[['base_exp']])
}))
res <- res[order(-res$base_nodes), ]
print(format(head(res, 20), digits = 3), row.names = FALSE)
w <- res$base_nodes
cat('node-weighted: sort', sum(res$sort_nodes_x * w) / sum(w), ' pair', sum(res$pair_nodes_x * w) / sum(w), '\n')
write.csv(res, file.path(S, 'step4', 'pair_share.csv'), row.names = FALSE)

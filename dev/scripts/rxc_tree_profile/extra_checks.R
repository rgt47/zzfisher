here <- 'analysis/scripts/rxc_tree_profile'
source(file.path(here, 'tables.R'))
for (f in c('rxc_plain', 'rxc_v1', 'rxc_v2')) Rcpp::sourceCpp(file.path(here, paste0(f, '.cpp')))
## Small p: diag(k, 3) against the stored brute-force values.
sp <- read.csv('analysis/data/derived_data/rxc_small_p.csv')
ks <- as.integer(sub('diag\\((\\d+), 3\\)', '\\1', sp$table))
rel <- t(sapply(seq_along(ks), function(i) {
  d <- diag(ks[i], 3); storage.mode(d) <- 'integer'
  abs(c(plain = rxc_plain(d), v1 = rxc_v1(d), v2 = rxc_v2(d)) - sp$p_brute[i]) / sp$p_brute[i]
}))
print(cbind(k = ks, p = signif(sp$p_brute, 3), signif(rel, 3)))
## By-depth counts for every table, and the split above / in the last free column.
f <- readRDS(file.path(here, 'flag_counts.rds'))
tabs <- c(mp[c('mp1', 'mp2', 'mp3', 'mp4')], rnd)
depth <- do.call(rbind, lapply(names(f), function(nm) {
  k <- f[[nm]]; d <- tabs[[nm]]; tm <- (nrow(d) - 1) * (ncol(d) - 1)
  tl <- (nrow(d) - 1) * (ncol(d) - 2) + 1
  data.frame(tab = nm, t = 1:tm, last_col = (1:tm) >= tl, node = k$node[2:(tm + 1)],
    child = k$child[2:(tm + 1)], pfx = k$pfx[2:(tm + 1)], wf = k$wf[2:(tm + 1)],
    tail = k$tail[2:(tm + 1)], bulk = k$bulk[2:(tm + 1)], desc = k$desc[2:(tm + 1)],
    pureU = k$pureU[2:(tm + 1)], pureS = k$pureS[2:(tm + 1)])
}))
write.csv(depth, file.path(here, 'depth_counts.csv'), row.names = FALSE)
## Descents whose child is still above the last free column: parent t < tl - 1.
sp2 <- do.call(rbind, lapply(split(depth, depth$tab), function(g) {
  tl <- min(g$t[g$last_col]); up <- g[g$t < tl - 1, ]; lo <- g[g$t >= tl - 1, ]
  data.frame(tab = g$tab[1], up_desc = sum(up$desc),
    up_pureS = round(sum(up$pureS) / max(1, sum(up$desc)), 3),
    up_pureU = round(sum(up$pureU) / max(1, sum(up$desc)), 4),
    low_desc = sum(lo$desc), low_pureS = round(sum(lo$pureS) / sum(lo$desc), 3),
    low_pureU = round(sum(lo$pureU) / sum(lo$desc), 3),
    growth = round(exp(mean(diff(log(g$node[g$node > 0 & !g$last_col])))), 2))
}))
print(sp2, row.names = FALSE)
write.csv(sp2, file.path(here, 'waste_split.csv'), row.names = FALSE)

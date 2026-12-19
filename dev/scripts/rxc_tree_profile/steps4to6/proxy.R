source('<workspace>/analysis/scripts/rxc_tree_profile/tables.R')
a <- rbind(cbind(set = 'train', read.csv('order_time_train.csv')),
           cbind(set = 'holdout', read.csv('order_time_holdout.csv')))
# Regenerate holdout tables exactly as order_time.R did.
set.seed(20261123)
rand_free <- function(m, c, n) {
  pr <- outer(rgamma(m, 2), rgamma(c, 2))
  d <- matrix(as.integer(rmultinom(1, n, pr / sum(pr))), m, c)
  d[rowSums(d) > 0, colSums(d) > 0, drop = FALSE]
}
specs <- list(c(3,4,60), c(4,3,60), c(3,5,45), c(5,3,45), c(4,4,40),
  c(4,5,32), c(5,4,32), c(3,6,36), c(6,3,36), c(5,5,26), c(4,6,26), c(6,4,26))
tabs <- c(mp[c('mp1', 'mp2', 'mp3', 'mp4')], rnd)
for (sp in specs) for (r in 1:3)
  tabs[[sprintf('h%dx%dn%d_%d', sp[1], sp[2], sp[3], r)]] <- rand_free(sp[1], sp[2], sp[3])
# Proxies (smaller is predicted cheaper), computed on an orientation.
lcomp <- function(tot, k) lchoose(tot + k - 1, k - 1)
px <- list(
  above = function(d) { cs <- sort(colSums(d)); m <- nrow(d)
    if (length(cs) <= 2) 0 else sum(lcomp(cs[seq_len(length(cs) - 2)], m)) },
  allcols = function(d) { cs <- sort(colSums(d)); sum(lcomp(cs[-length(cs)], nrow(d))) },
  cells = function(d) (nrow(d) - 1) * (ncol(d) - 2))
gm <- function(x) exp(mean(log(x)))
big <- a$asis_ms > 0.1
for (k in names(px)) for (r in c('asc', 'desc')) {
  pick <- sapply(seq_len(nrow(a)), function(i) {
    d <- tabs[[a$tab[i]]]
    keep <- px[[k]](d) <= px[[k]](t(d))
    if (keep) a[i, paste0('n_', r, '_asc')] else a[i, paste0('t_', r, '_asc')]
  })
  oracle <- pmin(a[[paste0('n_', r, '_asc')]], a[[paste0('t_', r, '_asc')]])
  cat(sprintf('%-8s rows %-4s gm all %.3f big %.3f worst big %.3f | oracle-orient big %.3f\n',
    k, r, gm(pick), gm(pick[big]), max(pick[big]), gm(oracle[big])))
}

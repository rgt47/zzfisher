## Keep vs transpose times (canonical order each) for every table so far.
S <- '<scratch>'
Rcpp::sourceCpp(file.path(S, 'step4/build/k_s1.cpp'))
source('<workspace>/analysis/scripts/rxc_tree_profile/tables.R')
tabs <- c(mp[c('mp1', 'mp2', 'mp3', 'mp4')], rnd)
set.seed(20261123)
rand_free <- function(m, c, n) {
  pr <- outer(rgamma(m, 2), rgamma(c, 2))
  d <- matrix(as.integer(rmultinom(1, n, pr / sum(pr))), m, c)
  d[rowSums(d) > 0, colSums(d) > 0, drop = FALSE]
}
for (sp in list(c(3,4,60), c(4,3,60), c(3,5,45), c(5,3,45), c(4,4,40),
  c(4,5,32), c(5,4,32), c(3,6,36), c(6,3,36), c(5,5,26), c(4,6,26), c(6,4,26)))
  for (r in 1:3) tabs[[sprintf('h%dx%dn%d_%d', sp[1], sp[2], sp[3], r)]] <- rand_free(sp[1], sp[2], sp[3])
set.seed(20261124)
rand_unif <- function(m, c, n) {
  r <- as.integer(rmultinom(1, n, rep(1, m)))
  cc <- as.integer(rmultinom(1, n, rep(1, c)))
  r2dtable(1, r, cc)[[1]]
}
for (sp in list(c(3,5,60), c(5,3,60), c(4,5,40), c(5,4,40), c(3,7,40),
  c(7,3,40), c(4,6,32), c(6,4,32), c(5,5,30), c(2,9,40), c(9,2,40),
  c(3,8,36), c(4,4,70))) for (gen in c('free', 'unif')) for (r in 1:2) {
  d <- if (gen == 'free') rand_free(sp[1], sp[2], sp[3]) else rand_unif(sp[1], sp[2], sp[3])
  tabs[[sprintf('v%s%dx%dn%d_%d', gen, sp[1], sp[2], sp[3], r)]] <- d
}
tm <- function(d) {
  t1 <- system.time(k_s1(d))[['elapsed']]
  if (t1 > 3) return(t1)
  if (t1 > 0.2) return(min(t1, system.time(k_s1(d))[['elapsed']]))
  kk <- 1L
  repeat { t <- system.time(for (i in seq_len(kk)) k_s1(d))[['elapsed']]; if (t > 0.2) break; kk <- kk * 4L }
  min(t, system.time(for (i in seq_len(kk)) k_s1(d))[['elapsed']]) / kk
}
canon <- function(d) d[order(-rowSums(d)), order(colSums(d)), drop = FALSE]
res <- list(); dl <- list()
for (nm in names(tabs)) {
  d <- tabs[[nm]]; storage.mode(d) <- 'integer'
  if (min(dim(d)) < 2) next
  a <- canon(d); b <- canon(t(d))
  ta <- tm(a)
  if (ta > 20) next
  tb <- tm(b)
  if (max(ta, tb) < 2e-4) next
  res[[nm]] <- data.frame(tab = nm, m = nrow(d), c = ncol(d), n = sum(d), keep_ms = 1e3 * ta, flip_ms = 1e3 * tb)
  dl[[nm]] <- d
}
res <- do.call(rbind, res)
write.csv(res, file.path(S, 'step4', 'orient_data.csv'), row.names = FALSE)
saveRDS(dl, file.path(S, 'step4', 'orient_tabs.rds'))
cat('rows', nrow(res), '\n')

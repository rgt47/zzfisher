## Time the step-1 kernel under 12 orderings of each table.
S <- '<scratch>'
library(fisherexacttestrx2, lib.loc = file.path(S, 'o2lib'))
k <- get('.rxc_tree_dp_cpp', asNamespace('fisherexacttestrx2'))
source('<workspace>/analysis/scripts/rxc_tree_profile/tables.R')
which_set <- commandArgs(TRUE)[1]
if (which_set == 'train') {
  tabs <- c(mp[c('mp1', 'mp2', 'mp3', 'mp4')], rnd)
} else {
  set.seed(20261123)
  rand_free <- function(m, c, n) {
    pr <- outer(rgamma(m, 2), rgamma(c, 2))
    d <- matrix(as.integer(rmultinom(1, n, pr / sum(pr))), m, c)
    d[rowSums(d) > 0, colSums(d) > 0, drop = FALSE]
  }
  specs <- list(c(3,4,60), c(4,3,60), c(3,5,45), c(5,3,45), c(4,4,40),
    c(4,5,32), c(5,4,32), c(3,6,36), c(6,3,36), c(5,5,26), c(4,6,26),
    c(6,4,26))
  tabs <- list()
  for (sp in specs) for (r in 1:3) {
    tabs[[sprintf('h%dx%dn%d_%d', sp[1], sp[2], sp[3], r)]] <-
      rand_free(sp[1], sp[2], sp[3])
  }
  tabs <- tabs[vapply(tabs, function(d) min(dim(d)) >= 2, TRUE)]
}
co <- function(d, how) {
  cs <- colSums(d)
  o <- switch(how, asc = order(cs), desc = order(-cs),
    asc_sw = { o <- order(cs); n <- length(o); o[c(seq_len(n - 2), n, n - 1)] })
  d[, o, drop = FALSE]
}
ro <- function(d, how) d[order(rowSums(d), decreasing = how == 'desc'), , drop = FALSE]
tm <- function(d) {
  t1 <- system.time(p <- k(d))[['elapsed']]
  if (t1 > 20) return(c(t1, p))
  if (t1 > 0.3) return(c(min(t1, system.time(k(d))[['elapsed']]), p))
  kk <- 1L
  repeat { t <- system.time(for (i in seq_len(kk)) k(d))[['elapsed']]; if (t > 0.3) break; kk <- kk * 4L }
  c(min(t, system.time(for (i in seq_len(kk)) k(d))[['elapsed']]) / kk, p)
}
res <- list()
for (nm in names(tabs)) {
  d0 <- tabs[[nm]]; storage.mode(d0) <- 'integer'
  base <- tm(d0)
  if (base[1] > 30) next
  v <- c(asis = base[1])
  for (tr in c('n', 't')) for (r in c('asc', 'desc')) for (cc in c('asc', 'desc', 'asc_sw')) {
    d <- if (tr == 't') t(d0) else d0
    if (ncol(d) < 3 && cc == 'asc_sw') { v[paste(tr, r, cc, sep = '_')] <- NA; next }
    d <- co(ro(d, r), cc)
    x <- tm(d)
    stopifnot(abs(x[2] - base[2]) <= 1e-9 * base[2])
    v[paste(tr, r, cc, sep = '_')] <- x[1]
  }
  res[[nm]] <- data.frame(tab = nm, m = nrow(d0), c = ncol(d0), n = sum(d0),
    asis_ms = 1e3 * base[1], t(round(v[-1] / v[1], 3)))
  cat(nm, format(1e3 * base[1], digits = 3), 'ms\n')
}
res <- do.call(rbind, res)
write.csv(res, file.path(S, 'step4', paste0('order_time_', which_set, '.csv')), row.names = FALSE)
print(res, row.names = FALSE)

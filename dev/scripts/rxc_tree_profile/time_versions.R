here <- 'analysis/scripts/rxc_tree_profile'
source(file.path(here, 'tables.R'))
for (f in c('rxc_plain', 'rxc_v1', 'rxc_v2')) Rcpp::sourceCpp(file.path(here, paste0(f, '.cpp')))
tm <- function(f, d) {
  t1 <- system.time(p <- f(d))[['elapsed']]
  reps <- if (t1 > 2) 1 else if (t1 > 0.05) 3 else 50
  if (reps > 1) t1 <- min(t1, replicate(reps, system.time(f(d))[['elapsed']]))
  if (t1 < 0.01) { k <- 200; t1 <- system.time(for (i in 1:k) f(d))[['elapsed']] / k }
  c(t1, p)
}
colasc <- function(d) d[, order(colSums(d)), drop = FALSE]
tabs <- c(mp[c('mp1', 'mp2', 'mp3', 'mp4')], rnd)
res <- lapply(names(tabs), function(nm) {
  d <- tabs[[nm]]
  ref <- fisher.test(d, workspace = 2e8)$p.value
  pk <- tm(rxc_plain, d); a <- tm(rxc_v1, d); b <- tm(rxc_v2, d)
  o <- tm(function(z) rxc_v2(colasc(z)), d)
  fx <- tm(function(z) fisher.test(z, workspace = 2e8)$p.value, d)
  stopifnot(max(abs(c(pk[2], a[2], b[2], o[2]) - ref)) / ref < 1e-9)
  data.frame(tab = nm, m = nrow(d), c = ncol(d), n = sum(d),
    pre_ms = 1e3 * pk[1], v1_ms = 1e3 * a[1], v2_ms = 1e3 * b[1],
    v2ord_ms = 1e3 * o[1], fisher_ms = 1e3 * fx[1])
})
res <- do.call(rbind, res)
res$v1_x <- res$pre_ms / res$v1_ms; res$v2_x <- res$pre_ms / res$v2_ms
res$v2ord_x <- res$pre_ms / res$v2ord_ms
print(format(res, digits = 3), row.names = FALSE)
write.csv(res, file.path(here, 'pre_post_timing.csv'), row.names = FALSE)
d <- mp$mp5
t5 <- system.time(p5 <- rxc_v2(colasc(d)))[['elapsed']]
cat('mp5 v2ord sec', t5, 'p', p5, 'fisher', fisher.test(d, workspace = 2e8)$p.value, '\n')

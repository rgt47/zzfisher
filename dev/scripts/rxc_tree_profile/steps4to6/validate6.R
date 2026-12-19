## Fresh-set timing of step 6 (sort, pairs) and full-group ties.
S <- '<scratch>'
bld <- function(nm, file) {
  src <- readLines(file.path(S, 'step4', file))
  src <- sub('Rcpp::export\\(name = "\\.rxc_tree_dp_cpp"\\)', 'Rcpp::export', src)
  src <- sub('double rxc_tree_dp_cpp\\(', paste0('double k_', nm, '('), src)
  f <- file.path(S, 'step4', 'build', paste0('k_', nm, '.cpp'))
  writeLines(src, f); Rcpp::sourceCpp(f, env = globalenv())
}
V <- c(s45 = 'rxc_s45.cpp', s6a = 'rxc_s6a.cpp', s6 = 'rxc_s6.cpp',
       s7 = 'rxc_s7.cpp', s8 = 'rxc_s8.cpp')
for (nm in names(V)) bld(nm, V[[nm]])
ks <- lapply(names(V), function(nm) get(paste0('k_', nm)))
names(ks) <- names(V)
tm <- function(f, d) {
  t1 <- system.time(p <- f(d))[['elapsed']]
  if (t1 > 3) return(c(t1, p))
  if (t1 > 0.2) return(c(min(t1, replicate(2, system.time(f(d))[['elapsed']])), p))
  kk <- 1L
  repeat { t <- system.time(for (i in seq_len(kk)) f(d))[['elapsed']]; if (t > 0.2) break; kk <- kk * 4L }
  c(min(t, replicate(2, system.time(for (i in seq_len(kk)) f(d))[['elapsed']])) / kk, p)
}
set.seed(20261124)
rand_free <- function(m, c, n) {
  pr <- outer(rgamma(m, 2), rgamma(c, 2))
  d <- matrix(as.integer(rmultinom(1, n, pr / sum(pr))), m, c)
  d[rowSums(d) > 0, colSums(d) > 0, drop = FALSE]
}
rand_unif <- function(m, c, n) {
  r <- as.integer(rmultinom(1, n, rep(1, m)))
  cc <- as.integer(rmultinom(1, n, rep(1, c)))
  r2dtable(1, r, cc)[[1]]
}
specs <- list(c(3,5,60), c(5,3,60), c(4,5,40), c(5,4,40), c(3,7,40),
  c(7,3,40), c(4,6,32), c(6,4,32), c(5,5,30), c(2,9,40), c(9,2,40),
  c(3,8,36), c(4,4,70))
res <- list()
for (sp in specs) for (gen in c('free', 'unif')) for (r in 1:2) {
  d <- if (gen == 'free') rand_free(sp[1], sp[2], sp[3]) else rand_unif(sp[1], sp[2], sp[3])
  storage.mode(d) <- 'integer'
  if (min(dim(d)) < 2) next
  v <- sapply(ks, function(f) tm(f, d))
  if (v[1, 's45'] < 2e-4) next
  stopifnot(max(abs(v[2, ] - v[2, 's7'])) <= 1e-8 * v[2, 's7'])
  stopifnot(abs(v[2, 's8'] - v[2, 's7']) <= 1e-12 * v[2, 's7'])
  res[[length(res) + 1]] <- data.frame(
    tab = sprintf('%s%dx%dn%d_%d', gen, sp[1], sp[2], sp[3], r),
    m = nrow(d), c = ncol(d), s45_ms = 1e3 * v[1, 's45'],
    sort_x = v[1, 's45'] / v[1, 's6a'], pair_x = v[1, 's6a'] / v[1, 's6'],
    step6_x = v[1, 's45'] / v[1, 's6'], ksum_x = v[1, 's6'] / v[1, 's7'],
    group_x = v[1, 's7'] / v[1, 's8'], all_x = v[1, 's45'] / v[1, 's8'])
  cat(res[[length(res)]]$tab, '\n')
}
res <- do.call(rbind, res)
write.csv(res, file.path(S, 'step4', 'validate6.csv'), row.names = FALSE)
print(format(res, digits = 3), row.names = FALSE)
gm <- function(x) exp(mean(log(x)))
for (sel in list(all = rep(TRUE, nrow(res)), over10ms = res$s45_ms > 10)) {
  cat(sprintf('N %d: gm sort %.3f pair %.3f step6 %.3f ksum %.3f group %.3f | min pair %.3f min group %.3f max group %.3f\n',
    sum(sel), gm(res$sort_x[sel]), gm(res$pair_x[sel]), gm(res$step6_x[sel]),
    gm(res$ksum_x[sel]), gm(res$group_x[sel]), min(res$pair_x[sel]),
    min(res$group_x[sel]), max(res$group_x[sel])))
}

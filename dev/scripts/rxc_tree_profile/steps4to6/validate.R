## Fresh-set validation of the step-4 orientation rule and of U2.
S <- '<scratch>'
bld <- function(nm, file) {
  src <- readLines(file.path(S, 'step4', file))
  src <- sub('Rcpp::export\\(name = "\\.rxc_tree_dp_cpp"\\)', 'Rcpp::export', src)
  src <- sub('double rxc_tree_dp_cpp\\(', paste0('double k_', nm, '('), src)
  f <- file.path(S, 'step4', 'build', paste0('k_', nm, '.cpp'))
  writeLines(src, f); Rcpp::sourceCpp(f, env = globalenv())
}
bld('s1', 'rxc_s1.cpp'); bld('s4', 'rxc_s4.cpp'); bld('s45', 'rxc_s45.cpp')
tm <- function(f, d) {
  t1 <- system.time(p <- f(d))[['elapsed']]
  if (t1 > 3) return(c(t1, p))
  if (t1 > 0.2) return(c(min(t1, replicate(2, system.time(f(d))[['elapsed']])), p))
  kk <- 1L
  repeat { t <- system.time(for (i in seq_len(kk)) f(d))[['elapsed']]; if (t > 0.2) break; kk <- kk * 4L }
  c(min(t, replicate(2, system.time(for (i in seq_len(kk)) f(d))[['elapsed']])) / kk, p)
}
canon <- function(d) d[order(-rowSums(d)), order(colSums(d)), drop = FALSE]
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
  a <- tm(k_s1, d)
  if (a[1] < 2e-4 || a[1] > 20) next
  b1 <- tm(k_s1, canon(d)); b2 <- tm(k_s1, canon(t(d)))
  x4 <- tm(k_s4, d); x45 <- tm(k_s45, d)
  stopifnot(max(abs(c(b1[2], b2[2], x4[2], x45[2]) - a[2])) <= 1e-9 * a[2])
  res[[length(res) + 1]] <- data.frame(tab = sprintf('%s%dx%dn%d_%d', gen, sp[1], sp[2], sp[3], r),
    m = nrow(d), c = ncol(d), n = sum(d), s1_ms = 1e3 * a[1],
    s4_x = a[1] / x4[1], oracle_x = a[1] / min(b1[1], b2[1]),
    s45_x = a[1] / x45[1], u2_over_s4 = x4[1] / x45[1])
  cat(res[[length(res)]]$tab, '\n')
}
res <- do.call(rbind, res)
write.csv(res, file.path(S, 'step4', 'validate.csv'), row.names = FALSE)
print(format(res, digits = 3), row.names = FALSE)
gm <- function(x) exp(mean(log(x)))
cat(sprintf('\nN %d  gm s4_x %.3f (min %.3f)  gm oracle_x %.3f  gm s45_x %.3f  gm u2/s4 %.3f (min %.3f, max %.3f)\n',
  nrow(res), gm(res$s4_x), min(res$s4_x), gm(res$oracle_x), gm(res$s45_x),
  gm(res$u2_over_s4), min(res$u2_over_s4), max(res$u2_over_s4)))
heavy <- res$s1_ms > 10
cat(sprintf('tables over 10 ms: %d  gm s4_x %.3f  gm u2/s4 %.3f\n', sum(heavy),
  gm(res$s4_x[heavy]), gm(res$u2_over_s4[heavy])))

## Heavier tables than the profiling set (FEXACT from about 0.1 s up),
## to check that merge on arrival (change 5), whose cost per
## transition grows with the classes already at the child, does not
## lose to the per-state merge of stage 4 when states hold many
## classes. Times stage 4, stage 6, the final build of version 5
## (.rxc_net_bound2_cpp) and raw FEXACT (median
## of three runs each) and records classes per reached state. The
## reference p-value is FEXACT's or, where FEXACT fails (it stops with
## an integer overflow of its path frequencies on some tied tables),
## that of the network sweep kernel .rxc_net_sweep_cpp.
##
## usage: FISHER_O2_LIB=<lib> Rscript v5_heavy.R
## Output: analysis/data/derived_data/rxc_net_bound_profile/v5_heavy.csv
here <- dirname(normalizePath(sub('--file=', '',
  grep('--file=', commandArgs(FALSE), value = TRUE))))
out <- file.path(here, '..', '..', 'data', 'derived_data',
  'rxc_net_bound_profile')
o2 <- Sys.getenv('FISHER_O2_LIB')
stopifnot(nzchar(o2))
pkg <- asNamespace(loadNamespace('fisherexacttestrx2', lib.loc = o2))
sweep <- get('.rxc_net_sweep_cpp', pkg)
v5 <- get('.rxc_net_bound2_cpp', pkg)
Sys.setenv(PKG_CXXFLAGS = '-O2')
cache <- file.path(tempdir(), 'build')
for (k in c(4, 6)) Rcpp::sourceCpp(file.path(here,
  sprintf('v5_stage%d.cpp', k)), cacheDir = cache)
C_Fexact <- stats:::C_Fexact
fx <- function(x) {
  for (ws in c(2e5, 2e6, 2e7, 2e8)) {
    p <- tryCatch(.Call(C_Fexact, x, c(-1, 100, 0), ws, 30L),
      error = function(e) NA)
    if (!is.na(p)) return(c(p = p, ws = ws))
  }
  c(p = NA, ws = NA)
}
rand_tied <- function(m, c, rho) {
  y <- matrix(0L, m, c)
  for (i in 1:m) {
    draw <- sample.int(c, rho, replace = TRUE)
    for (j in 1:c) y[i, j] <- sum(draw == j)
  }
  y
}
rand_free <- function(m, c, n) {
  pr <- outer(rgamma(m, 2), rgamma(c, 2))
  matrix(as.integer(rmultinom(1, n, pr / sum(pr))), m, c)
}
specs <- list(list('free', 7, 6, 32), list('free', 8, 5, 34),
  list('free', 6, 6, 40), list('tied', 7, 6, 6), list('tied', 8, 5, 6),
  list('tied', 6, 7, 7), list('free', 6, 6, 60), list('free', 7, 7, 50),
  list('free', 5, 5, 90), list('tied', 6, 6, 9))
set.seed(20261125L)
res <- list()
for (s in specs) for (r in 1:2) {
  repeat {
    x <- if (s[[1]] == 'tied') rand_tied(s[[2]], s[[3]], s[[4]]) else
      rand_free(s[[2]], s[[3]], s[[4]])
    if (all(colSums(x) > 0) && all(rowSums(x) > 0)) break
  }
  f <- fx(x)
  ref <- if (is.na(f[['p']])) sweep(x) else f[['p']]
  st <- v5_s6(x, stats = TRUE)
  p5 <- v5(x)
  stopifnot(abs(st$p - ref) < 1e-10, abs(v5_s4(x) - ref) < 1e-10,
    abs(p5 - ref) < 1e-10)
  L <- st$layers
  med3 <- function(g) median(replicate(3, system.time(g())[['elapsed']]))
  tm <- c(s4 = med3(function() v5_s4(x)), s6 = med3(function() v5_s6(x)),
    v5 = med3(function() v5(x)),
    fexact = if (is.na(f[['ws']])) NA else med3(function()
      .Call(C_Fexact, x, c(-1, 100, 0), f[['ws']], 30L)))
  res[[length(res) + 1L]] <- data.frame(spec = paste(unlist(s),
    collapse = '_'), m = nrow(x), c = ncol(x), n = sum(x),
    ws = f[['ws']], p = ref, fexact_failed = is.na(f[['p']]), s_s4 = tm[['s4']], s_s6 = tm[['s6']], s_v5 = tm[['v5']], dev_v5 = abs(p5 - ref),
    s_fexact = tm[['fexact']], reached = sum(L$reached),
    classes = sum(L$classes), max_cls_layer = max(L$classes /
      pmax(L$reached, 1)))
}
res <- do.call(rbind, res)
write.csv(res, file.path(out, 'v5_heavy.csv'), row.names = FALSE)
cat(sprintf('stage 6 / stage 4: median %.2f, range %.2f to %.2f\n',
  median(res$s_s6 / res$s_s4), min(res$s_s6 / res$s_s4),
  max(res$s_s6 / res$s_s4)))
q <- na.omit(res$s_s6 / res$s_fexact)
cat(sprintf(paste0('stage 6 / FEXACT: median %.2f, range %.2f to %.2f ',
  '(%d tables; FEXACT failed on %d)\n'), median(q), min(q), max(q),
  length(q), sum(res$fexact_failed)))

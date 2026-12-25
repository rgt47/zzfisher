## What each tree step of net_tree contributes, measured on the final
## code. nettree_switch.cpp is src/rxc_net_tree.cpp with two
## switches (settle, finish); with both on it runs net_tree's code
## path. Five builds of one source are timed together: both steps on,
## settlement off, finish off, both off; plus net_only
## (src/rxc_net_only.cpp), v5x_cand3.cpp (the pre-review copy
## that the first larger-table run timed) and raw FEXACT.
##
## Tables: paper 06's 200 random tables and the six problems of Mehta
## and Patel (v5x_tables.R); the 20 larger tables of v5x_heavy3.R
## (same seed and specifications); four real tables (below).
## Timing as in vseq_time.R: one untimed solve of each routine, then
## one interleaved microbenchmark call per table in random order,
## medians in microseconds. No process forks.
##
## Added 2026-12-18 for paper 08. Rerun the same day after the
## insertion cap and orientation rule entered src (nettree_switch.cpp
## ported to match); it now also times net_tree from src itself (src,
## which must agree with both), version 4 (src/rxc_net_lazy.cpp), and
## the 12 wide tables, so that it replaces v5x_time_lean.csv as the
## source of the main timing table. flipped marks tables on which the
## orientation rule builds the states from the longer margin (net_tree
## only; net_only keeps the shorter margin). md5 of the two src files
## are recorded in each row.
## usage: Rscript tree_steps_time.R
## Output (folder $ZZFISHER_BENCH_OUT, default results/ here): tree_steps_time.csv
here <- dirname(normalizePath(sub('--file=', '',
  grep('--file=', commandArgs(FALSE), value = TRUE))))
out <- Sys.getenv('ZZFISHER_BENCH_OUT', file.path(here, 'results'))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
src <- file.path(here, '..', '..', '..', 'src')   # package source tree
suppressMessages(library(microbenchmark))
Sys.setenv(PKG_CXXFLAGS = '-O2')
cache <- file.path(tempdir(), 'build')
Rcpp::sourceCpp(file.path(here, 'nettree_switch.cpp'), cacheDir = cache)
Rcpp::sourceCpp(file.path(src, 'rxc_net_only.cpp'), cacheDir = cache)
Rcpp::sourceCpp(file.path(here, 'v5x_cand3.cpp'), cacheDir = cache)
v5src <- local({
  e <- new.env()
  Rcpp::sourceCpp(file.path(src, 'rxc_net_tree.cpp'), cacheDir = cache, env = e)
  e$.rxc_net_tree_cpp
})
v4src <- local({
  e <- new.env()
  Rcpp::sourceCpp(file.path(src, 'rxc_net_lazy.cpp'), cacheDir = cache, env = e)
  e$.rxc_net_lazy_cpp
})
md5 <- unname(tools::md5sum(file.path(src, c('rxc_net_tree.cpp',
  'rxc_net_only.cpp'))))
source(file.path(here, 'v5x_tables.R'))
C_Fexact <- stats:::C_Fexact
fx <- function(x, ws) .Call(C_Fexact, x, c(-1, 100, 0), ws, 30L)
source(file.path(here, 'fexact_status.R'))
k_both <- function(x) nettree_switch(x, TRUE, TRUE)
k_nosettle <- function(x) nettree_switch(x, FALSE, TRUE)
k_nofinish <- function(x) nettree_switch(x, TRUE, FALSE)
k_none <- function(x) nettree_switch(x, FALSE, FALSE)
k_lean <- function(x) .rxc_net_only_cpp(x)
k_cand3 <- function(x) v5x_cand3(x)
k_src <- function(x) v5src(x)
k_v4 <- function(x) v4src(x)
kern <- c('both', 'nosettle', 'nofinish', 'none', 'lean', 'cand3', 'src',
  'v4')
## Same rule as margins() in src/rxc_net_tree.cpp.
flips <- function(x) {
  r <- rowSums(x)[rowSums(x) > 0]; cc <- colSums(x)[colSums(x) > 0]
  lo <- if (length(r) <= length(cc)) cc else r
  g <- abs(length(r) - length(cc))
  g >= 1 && g <= 3 && sum(duplicated(sort(lo))) >= 3
}

specs <- list(list('free', 7, 6, 32), list('free', 8, 5, 34),
  list('free', 6, 6, 40), list('tied', 7, 6, 6), list('tied', 8, 5, 6),
  list('tied', 6, 7, 7), list('free', 6, 6, 60), list('free', 7, 7, 50),
  list('free', 5, 5, 90), list('tied', 6, 6, 9))
set.seed(20261125L)
heavy <- list()
for (s in specs) for (r in 1:2) {
  repeat {
    x <- if (s[[1]] == 'tied') rand_tied(s[[2]], s[[3]], s[[4]]) else
      rand_free(s[[2]], s[[3]], s[[4]])
    if (all(colSums(x) > 0) && all(rowSums(x) > 0)) break
  }
  heavy[[paste0('heavy_', paste(unlist(s), collapse = '_'), '_', r)]] <- x
}

## Real tables.
## Pathologists' ratings of 118 slides (Landis and Koch 1977, as printed
## in Caffo and Booth 2001, Table 1; total checked against the print).
## Car type by number of cylinders, MASS::Cars93 (Lock 1993).
## Two radiologists' ratings of 110 mammograms (Kundel and Polansky
## 2003, Table A1, as in vcdExtra::Mammograms).
## Husband's by wife's rating of sexual fun (Agresti; vcd::SexualFun).
real <- list(
  real_pathologist = matrix(c(22, 2, 2, 0, 0, 5, 7, 14, 0, 0,
    0, 2, 36, 0, 0, 0, 1, 14, 7, 0, 0, 0, 3, 0, 3), 5, byrow = TRUE),
  real_cars93 = unclass(table(MASS::Cars93$Type, MASS::Cars93$Cylinders)),
  real_mammograms = matrix(c(34, 10, 2, 0, 6, 8, 8, 2, 2, 5, 4, 12,
    0, 1, 2, 14), 4, byrow = TRUE),
  real_sexfun = matrix(c(7, 7, 2, 3, 2, 8, 3, 7, 1, 5, 4, 9,
    2, 8, 9, 14), 4, byrow = TRUE))
real$real_cars93 <- real$real_cars93[, colSums(real$real_cars93) > 0]
stopifnot(sum(real$real_pathologist) == 118, sum(real$real_cars93) == 93,
  sum(real$real_mammograms) == 110, sum(real$real_sexfun) == 91)

cls <- prof[grepl('^mp_', names(prof))]
all <- c(cls, grid, wide, heavy, real)
set_of <- c(rep('classical', length(cls)), rep('grid', length(grid)),
  rep('wide', length(wide)), rep('heavy', length(heavy)),
  rep('real', length(real)))
load_now <- function() {
  if (file.exists('/proc/loadavg')) return(readLines('/proc/loadavg'))
  system2('sysctl', c('-n', 'vm.loadavg'), stdout = TRUE)
}
cat('load at start:', load_now(), '\n')

set.seed(20261218L)
res <- list()
for (t in seq_along(all)) {
  nm <- names(all)[t]
  x <- as_int(all[[nm]])
  once <- c(); p <- c()
  for (k in kern) {
    f <- get(paste0('k_', k))
    once[k] <- system.time(p[k] <- f(x))[['elapsed']]
  }
  ref <- p[['both']]
  stopifnot(abs(p[['src']] - ref) / ref < 1e-13)
  rel <- max(abs(p - ref) / ref)
  fs <- fexact_status(x, ref)
  ws <- fs$ws
  rel_fx <- if (is.na(ws)) NA else abs(fx(x, ws) - ref) / ref
  stopifnot(rel < 1e-9, is.na(rel_fx) || rel_fx < 1e-8)
  ex <- lapply(kern, function(k) call(paste0('k_', k), quote(x)))
  names(ex) <- kern
  if (!is.na(ws)) ex$fexact <- quote(fx(x, ws))
  t1 <- max(once)
  nt <- if (t1 > 1) 5L else if (t1 > 0.02) 11L else if (t1 > 0.002) 31L else 201L
  mb <- suppressWarnings(microbenchmark(list = ex, times = nt,
    control = list(order = 'random')))
  med <- tapply(mb$time, mb$expr, median) / 1e3
  row <- data.frame(set = set_of[t], table = nm, m = nrow(x), c = ncol(x),
    n = sum(x), short = min(dim(x)), flipped = flips(x), p = ref, rel_ours = rel,
    rel_fexact = rel_fx, fexact_wrong = fs$wrong, p_fexact = fs$p,
    fexact = if (is.na(ws)) NA else med[['fexact']])
  for (k in kern) row[[k]] <- med[[k]]
  row$md5_v5 <- md5[1]; row$md5_lean <- md5[2]
  res[[nm]] <- row
}
res <- do.call(rbind, res)
rownames(res) <- NULL
write.csv(res, file.path(out, 'tree_steps_time.csv'), row.names = FALSE)
cat('load at end:', load_now(), '\n')
cat(sprintf('src / both: median %.3f [%.2f, %.2f]\n', median(res$src / res$both),
  min(res$src / res$both), max(res$src / res$both)))
for (s in unique(res$set)) {
  d <- res[res$set == s, ]
  cat(sprintf('%-9s n=%3d  settle off %.2f  finish off %.2f  both off %.2f  net_only/both off %.2f\n',
    s, nrow(d), median(d$nosettle / d$both), median(d$nofinish / d$both),
    median(d$none / d$both), median(d$lean / d$none)))
}

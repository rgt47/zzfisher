## Benchmark of the two network changes of 2026-12-18 in
## src/rxc_net_bound2.cpp (insertion cap, orientation rule;
## docs/nettree_prototypes_2026-12-18.md). Times, in one process:
##   old     NetTree before the changes (src/rxc_net_bound2.cpp at the
##           commit 92333d3, the last before the changes; export
##           renamed)
##   new     NetTree now in src/
##   lean    NetOnly (src/rxc_net_bound_lean.cpp)
##   fexact  stats::fisher.test (FEXACT), workspace 2e8
## on the development tables (Mehta and Patel, grid, wide, larger,
## published), the 100 held-out grid tables (seed 20261201), and the
## 2 x 18 table of Requena and Martin Ciudad (2006).
## Interleaved microbenchmark, random order, medians in microseconds.
## Routines that took over 1 s in a first solve keep that single time
## (flagged); FEXACT is skipped past 60 s.
## Output: derived_data/rxc_net_bound_profile/new_elements_time.csv
here <- dirname(normalizePath(sub('--file=', '',
  grep('--file=', commandArgs(FALSE), value = TRUE))))
root <- normalizePath(file.path(here, '..', '..', '..'))
out <- file.path(root, 'analysis', 'data', 'derived_data',
  'rxc_net_bound_profile')
suppressMessages(library(microbenchmark))
Sys.setenv(PKG_CXXFLAGS = '-O2')
cache <- file.path(tempdir(), 'build')
commit <- system2('git', c('-C', root, 'rev-parse', '--short', '92333d3'),
  stdout = TRUE)
old_src <- system2('git', c('-C', root, 'show',
  '92333d3:src/rxc_net_bound2.cpp'), stdout = TRUE)
old_src <- sub('name = ".rxc_net_bound2_cpp"', 'name = "old_nettree"',
  sub('SEXP rxc_net_bound2_cpp\\(', 'SEXP old_nettree_cpp(', old_src))
stopifnot(sum(grepl('old_nettree', old_src)) == 2)
old_file <- file.path(tempdir(), 'old_nettree.cpp')
writeLines(old_src, old_file)
Rcpp::sourceCpp(old_file, cacheDir = cache)
Rcpp::sourceCpp(file.path(root, 'src', 'rxc_net_bound2.cpp'),
  cacheDir = cache)
Rcpp::sourceCpp(file.path(root, 'src', 'rxc_net_bound_lean.cpp'),
  cacheDir = cache)
source(file.path(here, 'v5x_tables.R'))

k_old <- function(x) old_nettree(x)
k_new <- function(x) .rxc_net_bound2_cpp(x)
k_lean <- function(x) .rxc_net_bound_lean_cpp(x)
k_fexact <- function(x) fisher.test(x, workspace = 2e8)$p.value
kern <- c('old', 'new', 'lean', 'fexact')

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
wide2 <- list(rm06_2x18 = rbind(
  c(8, 6, 3, 8, 4, 6, 5, 3, 4, 3, 3, 5, 4, 3, 6, 3, 5, 7),
  c(5, 7, 10, 4, 8, 6, 5, 5, 13, 14, 14, 10, 14, 15, 13, 15, 13, 6)))
cls <- prof[grepl('^mp_', names(prof))]
all <- c(cls, grid, held, wide, heavy, real, wide2)
set_of <- c(rep('classical', length(cls)), rep('grid', length(grid)),
  rep('held', length(held)), rep('wide', length(wide)),
  rep('heavy', length(heavy)), rep('real', length(real)), 'wide2x18')

## Same rule as margins() in src, to label the tables it flips.
flips <- function(x) {
  r <- rowSums(x)[rowSums(x) > 0]; cc <- colSums(x)[colSums(x) > 0]
  lo <- if (length(r) <= length(cc)) cc else r
  g <- abs(length(r) - length(cc))
  g >= 1 && g <= 3 && sum(duplicated(sort(lo))) >= 3
}

set.seed(20261218L)
res <- list()
for (t in seq_along(all)) {
  nm <- names(all)[t]
  x <- as_int(all[[nm]])
  once <- c(); p <- c()
  for (k in kern) {
    if (k == 'fexact' && !is.na(once['old']) && once['old'] > 30) {
      once[k] <- NA; p[k] <- NA; next
    }
    f <- get(paste0('k_', k))
    tt <- tryCatch(system.time(p[k] <- f(x))[['elapsed']],
      error = function(e) NA)
    once[k] <- tt
    if (is.na(tt)) p[k] <- NA
  }
  ours <- p[c('old', 'new', 'lean')]
  stopifnot(max(abs(ours - ours[1]) / ours[1]) < 1e-9)
  fast <- names(once)[!is.na(once) & once < 1]
  med <- c()
  if (length(fast)) {
    ex <- lapply(fast, function(k) call(paste0('k_', k), quote(x)))
    names(ex) <- fast
    t1 <- max(once[fast])
    nt <- if (t1 > 0.2) 5L else if (t1 > 0.02) 11L else if (t1 > 0.002) 31L else 201L
    mb <- suppressWarnings(microbenchmark(list = ex, times = nt,
      control = list(order = 'random')))
    med <- tapply(mb$time, mb$expr, median) / 1e3
  }
  row <- data.frame(set = set_of[t], table = nm, m = nrow(x), c = ncol(x),
    n = sum(x), short = min(dim(x)), flipped = flips(x), p = p[['new']],
    rel_ours = max(abs(ours - p[['new']]) / p[['new']]),
    rel_fexact = abs(p[['fexact']] - p[['new']]) / p[['new']],
    commit_old = commit)
  for (k in kern) {
    row[[k]] <- if (k %in% fast) med[[k]] else 1e6 * once[[k]]
    row[[paste0(k, '_single')]] <- !(k %in% fast)
  }
  res[[nm]] <- row
}
res <- do.call(rbind, res)
rownames(res) <- NULL
write.csv(res, file.path(out, 'new_elements_time.csv'), row.names = FALSE)
for (s in unique(res$set)) {
  d <- res[res$set == s, ]
  cat(sprintf('%-9s n=%3d  new/old %.2f  new/lean %.2f  new/fexact %.3f\n', s,
    nrow(d), median(d$new / d$old), median(d$new / d$lean),
    median(d$new / d$fexact, na.rm = TRUE)))
}

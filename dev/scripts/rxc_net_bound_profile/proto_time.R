## Phase D of docs/nettree_tree_review_plan_2026-12-18.md: three
## prototypes in nettree_proto.cpp, timed together on the development
## tables (no held-out tables here):
##   base   NetTree's code path (all defaults)
##   ins8   short-run insertion only for runs of at most 8 classes
##   ins0   no short-run insertion (always merge)
##   rev    two-column finish takes rows largest first
##   flip   state built from the other margin
## The flipped orientation can be far slower, so each table is first
## solved once by every variant, the flipped one in a child process
## with a 60 s limit. Variants that took under 1 s in that solve are
## timed in one interleaved microbenchmark call (random order),
## medians in microseconds; slower ones keep the single-solve time and
## are flagged.
## usage: Rscript proto_time.R [held]
##   with 'held', times base and flip only, on the held-out grid
##   (seed 20261201), for the final check of an orientation rule.
## Output: derived_data/rxc_net_bound_profile/proto_time[_held].csv
held_mode <- identical(commandArgs(TRUE)[1], 'held')
here <- dirname(normalizePath(sub('--file=', '',
  grep('--file=', commandArgs(FALSE), value = TRUE))))
out <- file.path(here, '..', '..', 'data', 'derived_data',
  'rxc_net_bound_profile')
suppressMessages(library(microbenchmark))
Sys.setenv(PKG_CXXFLAGS = '-O2')
cache <- file.path(tempdir(), 'build')
Rcpp::sourceCpp(file.path(here, 'nettree_proto.cpp'), cacheDir = cache)
source(file.path(here, 'v5x_tables.R'))

k_base <- function(x) nettree_proto(x)
k_ins8 <- function(x) nettree_proto(x, 8L)
k_ins0 <- function(x) nettree_proto(x, 0L)
k_rev <- function(x) nettree_proto(x, rev = TRUE)
k_flip <- function(x) nettree_proto(x, flip = TRUE)
kern <- if (held_mode) c('base', 'flip') else
  c('base', 'ins8', 'ins0', 'rev', 'flip')

if (held_mode) {
  all <- held
  set_of <- rep('held', length(held))
} else {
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
  cls <- prof[grepl('^mp_', names(prof))]
  all <- c(cls, grid, wide, heavy, real)
  set_of <- c(rep('classical', length(cls)), rep('grid', length(grid)),
    rep('wide', length(wide)), rep('heavy', length(heavy)),
    rep('real', length(real)))
}

flip_once <- function(x) {
  r <- tryCatch(callr::r(function(x, here, cache) {
    Sys.setenv(PKG_CXXFLAGS = '-O2')
    Rcpp::sourceCpp(file.path(here, 'nettree_proto.cpp'), cacheDir = cache)
    t <- system.time(p <- nettree_proto(x, flip = TRUE))[['elapsed']]
    c(p = p, t = t)
  }, list(x = x, here = here, cache = cache), timeout = 60),
    error = function(e) c(p = NA, t = NA))
  r
}
# Margin features for fitting an orientation rule.
feat <- function(x) {
  r <- rowSums(x)[rowSums(x) > 0]; cc <- colSums(x)[colSums(x) > 0]
  if (length(r) > length(cc)) { t <- r; r <- cc; cc <- t }
  data.frame(m_state = length(r), m_other = length(cc),
    distinct_state = length(unique(r)), distinct_other = length(unique(cc)),
    max_state = max(r), max_other = max(cc))
}

set.seed(20261218L)
res <- list()
for (t in seq_along(all)) {
  nm <- names(all)[t]
  x <- as_int(all[[nm]])
  once <- c(); p <- c()
  for (k in setdiff(kern, 'flip')) {
    f <- get(paste0('k_', k))
    once[k] <- system.time(p[k] <- f(x))[['elapsed']]
  }
  fo <- flip_once(x)
  once['flip'] <- fo[['t']]; p['flip'] <- fo[['p']]
  ok <- !is.na(p)
  rel <- max(abs(p[ok] - p[['base']]) / p[['base']])
  stopifnot(rel < 1e-9)
  fast <- names(once)[!is.na(once) & once < 1]
  ex <- lapply(fast, function(k) call(paste0('k_', k), quote(x)))
  names(ex) <- fast
  t1 <- max(once[fast])
  nt <- if (t1 > 0.2) 5L else if (t1 > 0.02) 11L else if (t1 > 0.002) 31L else 201L
  med <- if (length(ex)) {
    mb <- suppressWarnings(microbenchmark(list = ex, times = nt,
      control = list(order = 'random')))
    tapply(mb$time, mb$expr, median) / 1e3
  } else c()
  row <- data.frame(set = set_of[t], table = nm, m = nrow(x), c = ncol(x),
    n = sum(x), short = min(dim(x)), p = p[['base']], rel = rel,
    feat(x))
  for (k in kern) {
    row[[k]] <- if (k %in% fast) med[[k]] else 1e6 * once[[k]]
    row[[paste0(k, '_single')]] <- !(k %in% fast)
  }
  res[[nm]] <- row
}
res <- do.call(rbind, res)
rownames(res) <- NULL
write.csv(res, file.path(out, if (held_mode) 'proto_time_held.csv' else
  'proto_time.csv'), row.names = FALSE)
for (s in unique(res$set)) {
  d <- res[res$set == s, ]
  cat(sprintf('%-9s n=%3d', s, nrow(d)))
  for (k in setdiff(kern, 'base'))
    cat(sprintf('  %s %.2f', k, median(d[[k]] / d$base, na.rm = TRUE)))
  cat('\n')
}

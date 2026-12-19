## The m x c tree kernel (.rxc_tree_dp_cpp, tree-rxc-dp) against
## version 5 and raw FEXACT on the same random tables as v5_grid.R
## (paper 06's grid; the draws are regenerated from the same seed).
## The tree kernel is skipped on a table when one solve takes over 2 s.
##
## usage: FISHER_O2_LIB=<lib> Rscript tree_grid.R [seed] [tag]
## Output: analysis/data/derived_data/rxc_net_bound_profile/
##   tree_grid.csv, or tree_grid_<tag>.csv when a tag is given
here <- dirname(normalizePath(sub('--file=', '',
  grep('--file=', commandArgs(FALSE), value = TRUE))))
out <- file.path(here, '..', '..', 'data', 'derived_data',
  'rxc_net_bound_profile')
args <- commandArgs(TRUE)
seed <- if (length(args) >= 1) as.integer(args[1]) else 20261124L
tag <- if (length(args) >= 2) paste0('_', args[2]) else ''
o2 <- Sys.getenv('FISHER_O2_LIB')
stopifnot(nzchar(o2))
suppressMessages(library(microbenchmark))
ns <- asNamespace(loadNamespace('fisherexacttestrx2', lib.loc = o2))
v5 <- get('.rxc_net_bound2_cpp', ns)
tree <- get('.rxc_tree_dp_cpp', ns)
C_Fexact <- stats:::C_Fexact
fx <- function(x, ws) .Call(C_Fexact, x, c(-1, 100, 0), ws, 30L)
ws_of <- function(x) {
  for (ws in c(2e5, 2e6, 2e7, 2e8)) if (!is.na(tryCatch(fx(x, ws),
    error = function(e) NA))) return(ws)
  NA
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
specs <- list(
  list('tied', 3, 3, 6), list('tied', 4, 3, 5), list('tied', 3, 3, 12),
  list('tied', 4, 3, 9), list('tied', 5, 3, 7), list('tied', 6, 3, 5),
  list('tied', 3, 4, 10), list('tied', 4, 4, 6), list('tied', 6, 4, 5),
  list('tied', 5, 5, 4), list('tied', 5, 5, 7), list('tied', 6, 5, 5),
  list('tied', 7, 5, 5), list('tied', 6, 6, 5),
  list('free', 3, 3, 40), list('free', 4, 3, 36), list('free', 5, 3, 35),
  list('free', 3, 4, 40), list('free', 4, 4, 30), list('free', 6, 4, 30),
  list('free', 5, 5, 30), list('free', 6, 5, 30), list('free', 6, 6, 28))
set.seed(seed)
tabs <- list()
for (s in specs) for (r in 1:5) {
  dat <- if (s[[1]] == 'tied') rand_tied(s[[2]], s[[3]], s[[4]]) else
    rand_free(s[[2]], s[[3]], s[[4]])
  if (any(colSums(dat) == 0L) || any(rowSums(dat) == 0L)) next
  tabs[[length(tabs) + 1L]] <- list(kind = s[[1]], spec = paste(unlist(s),
    collapse = '_'), dat = dat)
}
res <- list()
for (t in tabs) {
  x <- t$dat; ws <- ws_of(x)
  if (is.na(ws)) next
  p_ref <- fx(x, ws)
  t_tree <- system.time(p_tree <- tree(x))[['elapsed']]
  ok <- t_tree <= 2
  if (ok) stopifnot(abs(p_tree - p_ref) < 1e-10)
  t1 <- max(t_tree, system.time(v5(x))[['elapsed']])
  nt <- if (t1 > 0.2) 5L else if (t1 > 0.02) 11L else if (t1 > 0.002) 31L
    else 101L
  ex <- list(v5 = quote(v5(x)), fexact = quote(fx(x, ws)))
  if (ok) ex$tree <- quote(tree(x))
  mb <- suppressWarnings(microbenchmark(list = ex, times = nt,
    control = list(order = 'random')))
  med <- tapply(mb$time, mb$expr, median) / 1e3
  res[[length(res) + 1L]] <- data.frame(kind = t$kind, spec = t$spec,
    m = nrow(x), c = ncol(x), n = sum(x), short = min(dim(x)),
    us_fexact = med[['fexact']], us_v5 = med[['v5']],
    us_tree = if (ok) med[['tree']] else NA, tree_s_once = t_tree)
}
res <- do.call(rbind, res)
write.csv(res, file.path(out, paste0('tree_grid', tag, '.csv')),
  row.names = FALSE)
res$best <- pmin(res$us_v5, res$us_tree, na.rm = TRUE)
summ <- function(d) data.frame(n = nrow(d), tree_ok = sum(!is.na(d$us_tree)),
  tree_med = round(median(d$us_tree / d$us_fexact, na.rm = TRUE), 2),
  tree_faster = sum(d$us_tree < d$us_fexact, na.rm = TRUE),
  v5_med = round(median(d$us_v5 / d$us_fexact), 2),
  v5_faster = sum(d$us_v5 < d$us_fexact),
  best_med = round(median(d$best / d$us_fexact), 2),
  best_faster = sum(d$best < d$us_fexact))
cat('time / raw FEXACT by shorter side\n')
print(do.call(rbind, lapply(split(res, res$short), summ)))
cat('\nall tables\n'); print(summ(res))

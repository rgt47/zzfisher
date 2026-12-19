## Version 5 against version 4 and FEXACT on paper 06's random table
## grid: the 23 'tied' and 'free' specifications of
## benchmark_rxc_net_bound.R, five draws each, dropping draws with an
## empty row or column as paper 06 did. The tables are drawn up front
## from the given seed (default 20261124), so they follow paper 06's
## distribution but are not paper 06's tables (there the draws were
## interleaved with microbenchmark's random ordering). FEXACT is
## timed both raw (.Call at the smallest workspace that succeeds,
## trying R's default 2e5 first) and through fisher.test(), which
## paper 06 used and which adds R-level overhead.
##
## usage: FISHER_O2_LIB=<lib> Rscript v5_grid.R [seed] [tag]
## Output: analysis/data/derived_data/rxc_net_bound_profile/
##   v5_grid.csv, or v5_grid_<tag>.csv when a tag is given
here <- dirname(normalizePath(sub('--file=', '',
  grep('--file=', commandArgs(FALSE), value = TRUE))))
out <- file.path(here, '..', '..', 'data', 'derived_data',
  'rxc_net_bound_profile')
dir.create(out, showWarnings = FALSE)
args <- commandArgs(TRUE)
seed <- if (length(args) >= 1) as.integer(args[1]) else 20261124L
tag <- if (length(args) >= 2) paste0('_', args[2]) else ''
o2 <- Sys.getenv('FISHER_O2_LIB')
stopifnot(nzchar(o2))
suppressMessages(library(microbenchmark))
ns <- asNamespace(loadNamespace('fisherexacttestrx2', lib.loc = o2))
v4 <- get('.rxc_net_bound_cpp', ns)
v5 <- get('.rxc_net_bound2_cpp', ns)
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
  stopifnot(abs(v5(x) - p_ref) < 1e-10, abs(v4(x) - p_ref) < 1e-10)
  t1 <- system.time(v4(x))[['elapsed']]
  if (t1 > 10) next
  nt <- if (t1 > 1) 3L else if (t1 > 0.02) 9L else if (t1 > 0.002) 31L
    else 101L
  mb <- suppressWarnings(microbenchmark(v4 = v4(x), v5 = v5(x),
    fexact = fx(x, ws), fisher = fisher.test(x, workspace = ws),
    times = nt, control = list(order = 'random')))
  med <- tapply(mb$time, mb$expr, median) / 1e3
  res[[length(res) + 1L]] <- data.frame(kind = t$kind, spec = t$spec,
    m = nrow(x), c = ncol(x), n = sum(x), workspace = ws, p = p_ref,
    us_v4 = med[['v4']], us_v5 = med[['v5']], us_fexact = med[['fexact']],
    us_fisher = med[['fisher']])
}
res <- do.call(rbind, res)
write.csv(res, file.path(out, paste0('v5_grid', tag, '.csv')), row.names = FALSE)
r5 <- res$us_v5 / res$us_fexact
cat(sprintf(paste0('%d tables. v5 / raw FEXACT: median %.2f, geometric ',
  'mean %.2f, faster on %d; total time v5 %.0f us vs FEXACT %.0f us\n'),
  nrow(res), median(r5), exp(mean(log(r5))), sum(r5 < 1),
  sum(res$us_v5), sum(res$us_fexact)))
cat(sprintf(paste0('v4 / raw FEXACT: median %.2f; v5 / fisher.test: ',
  'median %.2f; v4 / v5: median %.2f\n'),
  median(res$us_v4 / res$us_fexact), median(res$us_v5 / res$us_fisher),
  median(res$us_v4 / res$us_v5)))
for (k in c('tied', 'free')) {
  d <- res[res$kind == k, ]
  cat(sprintf('%s (%d): v5 / raw FEXACT median %.2f, faster on %d\n', k,
    nrow(d), median(d$us_v5 / d$us_fexact), sum(d$us_v5 < d$us_fexact)))
}
cat('tables per specification:\n')
print(table(res$spec))
agg <- aggregate(cbind(fexact_us = us_fexact, v4 = us_v4 / us_fexact,
  v5 = us_v5 / us_fexact) ~ kind + m + c + spec, res, median)
print(agg[order(agg$kind, agg$fexact_us), ], digits = 3, row.names = FALSE)

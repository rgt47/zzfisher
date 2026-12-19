## Option 2 of the hybrid sketch: stage 7 (v5_stage7.cpp, tree-style
## finish of the last two columns) against stage 6 (= version 5) and
## raw FEXACT (smallest workspace that succeeds, 2e5 first), on the
## profiling tables and on paper 06's grid for seeds 20261124 and
## 20261126 (the tables of v5_grid.R and tree_grid.R). Interleaved
## in random order, medians.
##
## usage: Rscript v5_twocol_time.R
## Output: analysis/data/derived_data/rxc_net_bound_profile/
##   v5_twocol_time.csv
here <- dirname(normalizePath(sub('--file=', '',
  grep('--file=', commandArgs(FALSE), value = TRUE))))
out <- file.path(here, '..', '..', 'data', 'derived_data',
  'rxc_net_bound_profile')
suppressMessages(library(microbenchmark))
Sys.setenv(PKG_CXXFLAGS = '-O2')
for (k in 6:7) Rcpp::sourceCpp(file.path(here, sprintf('v5_stage%d.cpp',
  k)), cacheDir = file.path(tempdir(), 'build'))
C_Fexact <- stats:::C_Fexact
fx <- function(x, ws) .Call(C_Fexact, x, c(-1, 100, 0), ws, 30L)
ws_of <- function(x) {
  for (ws in c(2e5, 2e6, 2e7, 2e8)) if (!is.na(tryCatch(fx(x, ws),
    error = function(e) NA))) return(ws)
  NA
}
## tables.R defines its own 'specs'; source it before ours.
source(file.path(here, 'tables.R'))
profile_tabs <- tabs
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
grid <- function(seed) {
  set.seed(seed)
  tabs <- list()
  for (s in specs) for (r in 1:5) {
    dat <- if (s[[1]] == 'tied') rand_tied(s[[2]], s[[3]], s[[4]]) else
      rand_free(s[[2]], s[[3]], s[[4]])
    if (any(colSums(dat) == 0L) || any(rowSums(dat) == 0L)) next
    tabs[[sprintf('g%d_%s_%d', seed, paste(unlist(s), collapse = '_'),
      r)]] <- dat
  }
  tabs
}
all <- c(profile_tabs, grid(20261124L), grid(20261126L))
res <- list()
for (nm in names(all)) {
  x <- all[[nm]]; storage.mode(x) <- 'integer'
  ws <- ws_of(x)
  if (is.na(ws)) next
  p_ref <- fx(x, ws)
  stopifnot(abs(v5_s7(x) - p_ref) < 1e-10, abs(v5_s6(x) - p_ref) < 1e-10)
  t1 <- system.time(v5_s6(x))[['elapsed']]
  nt <- if (t1 > 0.02) 11L else if (t1 > 0.002) 31L else 101L
  mb <- suppressWarnings(microbenchmark(s6 = v5_s6(x), s7 = v5_s7(x),
    fexact = fx(x, ws), times = nt, control = list(order = 'random')))
  med <- tapply(mb$time, mb$expr, median) / 1e3
  res[[nm]] <- data.frame(table = nm, set = if (grepl('^g', nm))
    'grid' else 'profile', m = nrow(x), c = ncol(x), n = sum(x),
    short = min(dim(x)), us_fexact = med[['fexact']], us_s6 = med[['s6']],
    us_s7 = med[['s7']])
}
res <- do.call(rbind, res); rownames(res) <- NULL
write.csv(res, file.path(out, 'v5_twocol_time.csv'), row.names = FALSE)
summ <- function(d) data.frame(n = nrow(d),
  s7_over_s6 = round(median(d$us_s7 / d$us_s6), 2),
  s6_fx = round(median(d$us_s6 / d$us_fexact), 2),
  s7_fx = round(median(d$us_s7 / d$us_fexact), 2),
  s6_faster = sum(d$us_s6 < d$us_fexact),
  s7_faster = sum(d$us_s7 < d$us_fexact),
  s7_gm = round(exp(mean(log(d$us_s7 / d$us_fexact))), 2))
g <- res[res$set == 'grid', ]
cat('grid, by shorter side\n')
print(do.call(rbind, lapply(split(g, g$short), summ)))
cat('grid, all\n'); print(summ(g))
cat('profiling tables\n'); print(summ(res[res$set == 'profile', ]))
cat('classical\n')
cl <- res[grepl('^mp_', res$table), ]
print(cbind(cl['table'], round(cl[c('us_s6', 'us_s7')] / cl$us_fexact,
  2)), row.names = FALSE)

## Paired timing of t2x variants against the unchanged tree kernel
## (t2r_base.cpp), raw FEXACT (smallest workspace that succeeds, from
## 2e5) and the current version 5, all in one microbenchmark call per
## table, random order, medians. Tables larger than 5 x 5 are not
## timed; a table on which one base solve exceeds 2 s is skipped and
## listed.
##
## usage: Rscript t2r_time.R <tag> <sets> [name=file.cpp:export ...]
##   sets: comma-separated subset of grid, held, fresh, sparse, fixed;
##         append :small or :mid to restrict the sizes, or :all to
##         time every table of the set; T2R_CAP (seconds, default 2)
##         sets the cap on one base solve
## Output: derived_data/rxc_tree_profile/t2r_time_<tag>.csv
args <- commandArgs(TRUE)
source(file.path(dirname(normalizePath(sub('--file=', '', grep('--file=',
  commandArgs(FALSE), value = TRUE)))), 't2r_common.R'))
suppressMessages(library(microbenchmark))
kern <- c(list(base = k_base), parse_vars(args[-(1:2)]))
for (k in names(kern)) assign(paste0('k_', k), kern[[k]])
all <- list()
for (s in strsplit(args[2], ',')[[1]]) {
  p <- strsplit(s, ':')[[1]]
  tb <- if (length(p) > 1 && p[2] == 'all') get(p[1]) else
    keep(get(p[1]), if (length(p) > 1) p[2] else c('small', 'mid'))
  names(tb) <- paste0(p[1], '.', names(tb))
  all <- c(all, tb)
}
cap <- as.numeric(Sys.getenv('T2R_CAP', '2'))   # seconds per base solve
res <- list(); skipped <- character()
for (nm in names(all)) {
  x <- as_int(all[[nm]]); ws <- ws_of(x)
  if (is.na(ws)) next
  p_ref <- fx(x, ws)
  t1 <- system.time(p1 <- k_base(x))[['elapsed']]
  if (t1 > cap) { skipped <- c(skipped, nm); next }
  for (k in names(kern)) stopifnot(abs(kern[[k]](x) - p_ref) < 1e-10)
  nt <- if (t1 > 2) 3L else if (t1 > 0.2) 5L else if (t1 > 0.02) 11L else
    if (t1 > 0.002) 31L else 201L
  ex <- c(list(fexact = quote(fx(x, ws)), v5 = quote(k_v5(x))),
    lapply(names(kern), function(k) call(paste0('k_', k), quote(x))))
  names(ex) <- c('fexact', 'v5', names(kern))
  mb <- suppressWarnings(microbenchmark(list = ex, times = nt,
    control = list(order = 'random')))
  med <- tapply(mb$time, mb$expr, median) / 1e3
  res[[nm]] <- data.frame(table = nm, set = sub('\\..*', '', nm),
    m = nrow(x), c = ncol(x), n = sum(x), size = size_of(x), t(med))
}
res <- do.call(rbind, res); rownames(res) <- NULL
write.csv(res, file.path(out, sprintf('t2r_time_%s.csv', args[1])),
  row.names = FALSE)
if (length(skipped)) cat(sprintf('skipped (base > %g s):', cap), skipped, '\n')
for (k in names(kern)) {
  cat(sprintf('\n== %s: medians of time ratios; counts of tables\n', k))
  f <- function(d) round(c(n = nrow(d),
    vs_base = median(d[[k]] / d$base), vs_base_gm = gm(d[[k]] / d$base),
    vs_base_max = max(d[[k]] / d$base),
    vs_fx = median(d[[k]] / d$fexact), vs_v5 = median(d[[k]] / d$v5),
    beats_fx = sum(d[[k]] < d$fexact), beats_v5 = sum(d[[k]] < d$v5),
    fastest = sum(d[[k]] < pmin(d$fexact, d$v5))), 2)
  print(rbind(t(sapply(split(res, list(res$set, res$size), drop = TRUE),
    f)), all = f(res)))
}

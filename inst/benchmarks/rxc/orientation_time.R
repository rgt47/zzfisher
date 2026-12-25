## The orientation rule of net_tree on its own, and net_tree on tables
## that played no part in choosing the rule. The rule was fitted on 242
## tables that include the 200 random tables (grid) of v5x_tables.R; the
## 100 tables of the same design with seed 20261201 (held) were kept for
## checking it. Timed together on both sets: net_tree with the rule on
## and off (nettree_switch.cpp), net_tree and net_only from src, and raw
## FEXACT. Timing as in tree_steps_time.R.
## usage: Rscript orientation_time.R
## Output (folder $ZZFISHER_BENCH_OUT, default results/ here):
##   orientation_time.csv
here <- dirname(normalizePath(sub('--file=', '',
  grep('--file=', commandArgs(FALSE), value = TRUE))))
out <- Sys.getenv('ZZFISHER_BENCH_OUT', file.path(here, 'results'))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
src <- file.path(here, '..', '..', '..', 'src')
suppressMessages(library(microbenchmark))
Sys.setenv(PKG_CXXFLAGS = '-O2')
cache <- file.path(tempdir(), 'build')
Rcpp::sourceCpp(file.path(here, 'nettree_switch.cpp'), cacheDir = cache)
Rcpp::sourceCpp(file.path(src, 'rxc_net_tree.cpp'), cacheDir = cache)
Rcpp::sourceCpp(file.path(src, 'rxc_net_only.cpp'), cacheDir = cache)
source(file.path(here, 'v5x_tables.R'))
source(file.path(here, 'fexact_status.R'))
k_rule_on <- function(x) nettree_switch(x)
k_rule_off <- function(x) nettree_switch(x, orient = FALSE)
k_net_tree <- function(x) .rxc_net_tree_cpp(x)
k_net_only <- function(x) .rxc_net_only_cpp(x)
C_Fexact <- stats:::C_Fexact
kern <- c('rule_on', 'rule_off', 'net_tree', 'net_only')
flips <- function(x) {
  r <- rowSums(x)
  cc <- colSums(x)
  lo <- if (length(r) <= length(cc)) cc else r
  g <- abs(length(r) - length(cc))
  g >= 1 && g <= 3 && sum(duplicated(sort(lo))) >= 3
}
all <- c(grid, held)
set_of <- rep(c('grid', 'held'), c(length(grid), length(held)))
set.seed(20261224L)
res <- list()
for (t in seq_along(all)) {
  x <- as_int(all[[t]])
  p <- vapply(kern, function(k) get(paste0('k_', k))(x), numeric(1))
  stopifnot(max(abs(p - p[1])) / p[1] < 1e-11)
  fs <- fexact_status(x, p[[1]])
  stopifnot(!is.na(fs$ws))
  ws <- fs$ws
  ex <- lapply(kern, function(k) call(paste0('k_', k), quote(x)))
  names(ex) <- kern
  ex$fexact <- quote(.Call(C_Fexact, x, c(-1, 100, 0), ws, 30L))
  t1 <- max(vapply(ex, function(e) system.time(eval(e))[['elapsed']],
    numeric(1)))
  nt <- if (t1 > 0.02) 11L else if (t1 > 0.002) 31L else 201L
  mb <- suppressWarnings(microbenchmark(list = ex, times = nt,
    control = list(order = 'random')))
  med <- tapply(mb$time, mb$expr, median) / 1e3
  res[[t]] <- data.frame(set = set_of[t], table = names(all)[t],
    m = nrow(x), c = ncol(x), n = sum(x), flipped = flips(x), p = p[[1]],
    as.list(med[c(kern, 'fexact')]))
}
res <- do.call(rbind, res)
write.csv(res, file.path(out, 'orientation_time.csv'), row.names = FALSE)
for (s in unique(res$set)) {
  d <- res[res$set == s, ]
  f <- d[d$flipped, ]
  r <- d$net_tree / d$fexact
  cat(sprintf(paste('%s n=%d net_tree/FEXACT %.2f [%.2f, %.2f] faster %d;',
    'rule applies to %d, on/off %.2f [%.2f, %.2f], slower on %d\n'), s,
    nrow(d), median(r), min(r), max(r), sum(r < 1), nrow(f),
    median(f$rule_on / f$rule_off), min(f$rule_on / f$rule_off),
    max(f$rule_on / f$rule_off), sum(f$rule_on > f$rule_off)))
}

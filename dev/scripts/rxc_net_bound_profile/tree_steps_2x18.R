## The tree steps of NetTree switched off one at a time on the 2 x 18
## table of Requena and Martin Ciudad (2006), where NetTree is slower
## than NetOnly (v5_hard_tables.csv); and, separately, the short-run
## insertion of carried classes switched off ('noinsert'). Uses nettree_switch_v1.cpp (NetTree before the insertion cap of 2026-12-18), as in
## tree_steps_time.R. Each routine solves the table three times, in
## random order; medians in seconds. No process forks.
##
## Added 2026-12-18 for paper 08.
## usage: Rscript tree_steps_2x18.R
## Output: analysis/data/derived_data/rxc_net_bound_profile/
##   tree_steps_2x18.csv
here <- dirname(normalizePath(sub('--file=', '',
  grep('--file=', commandArgs(FALSE), value = TRUE))))
out <- file.path(here, '..', '..', 'data', 'derived_data',
  'rxc_net_bound_profile')
src <- file.path(here, '..', '..', '..', 'src')
Sys.setenv(PKG_CXXFLAGS = '-O2')
cache <- file.path(tempdir(), 'build')
Rcpp::sourceCpp(file.path(here, 'nettree_switch_v1.cpp'), cacheDir = cache)
Rcpp::sourceCpp(file.path(src, 'rxc_net_bound_lean.cpp'), cacheDir = cache)
x <- rbind(c(8, 6, 3, 8, 4, 6, 5, 3, 4, 3, 3, 5, 4, 3, 6, 3, 5, 7),
  c(5, 7, 10, 4, 8, 6, 5, 5, 13, 14, 14, 10, 14, 15, 13, 15, 13, 6))
storage.mode(x) <- 'integer'
rt <- list(
  both = function() nettree_switch(x, TRUE, TRUE),
  nosettle = function() nettree_switch(x, FALSE, TRUE),
  nofinish = function() nettree_switch(x, TRUE, FALSE),
  none = function() nettree_switch(x, FALSE, FALSE),
  noinsert = function() nettree_switch(x, TRUE, TRUE, FALSE, FALSE),
  lean = function() .rxc_net_bound_lean_cpp(x))
set.seed(20261218L)
tm <- setNames(vector('list', length(rt)), names(rt))
p <- c()
for (rep in 1:3) for (k in sample(names(rt))) {
  tm[[k]] <- c(tm[[k]], system.time(p[k] <- rt[[k]]())[['elapsed']])
}
stopifnot(max(abs(p - p[['both']])) / p[['both']] < 1e-12,
  abs(p[['both']] - 0.051572) < 5e-7)
res <- data.frame(routine = names(rt), p = p[names(rt)],
  seconds = sapply(tm, median))
write.csv(res, file.path(out, 'tree_steps_2x18.csv'), row.names = FALSE)
print(res, row.names = FALSE)

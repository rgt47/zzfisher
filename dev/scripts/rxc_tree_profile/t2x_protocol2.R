## Second protocol experiment: does the fork that
## benchmark_rxc_tree_dp_fexact.R makes before timing (its budgeted
## trial solve, parallel::mcparallel) change the times? Sparse 3 x 3
## and 3 x 4 tables; each routine in its own 15-replicate call:
##   plain       no fork before timing
##   fork_fx     fork, then FEXACT, then the tree (the stored order)
##   fork_tree   fork, then the tree, then FEXACT
##
## usage: Rscript t2x_protocol2.R
## Output: derived_data/rxc_tree_profile/t2x_protocol2.csv
source(file.path(dirname(normalizePath(sub('--file=', '', grep('--file=',
  commandArgs(FALSE), value = TRUE)))), 't2x_common.R'))
suppressMessages({ library(microbenchmark); library(parallel) })
tabs <- keep(sparse, 'small')
tabs <- tabs[sapply(tabs, size_of) %in% c('3x3', '3x4')]
sep <- function(f) median(microbenchmark(f(), times = 15L)$time) / 1e3
do_fork <- function(x) {
  job <- mcparallel(k_base(x))
  mccollect(job, wait = FALSE, timeout = 60)
}
res <- list()
for (nm in names(tabs)) {
  x <- as_int(tabs[[nm]]); ws <- ws_of(x)
  f_fx <- function() fx(x, ws); f_tr <- function() k_base(x)
  p_fx <- sep(f_fx); p_tr <- sep(f_tr)
  do_fork(x); a_fx <- sep(f_fx); a_tr <- sep(f_tr)
  do_fork(x); b_tr <- sep(f_tr); b_fx <- sep(f_fx)
  res[[nm]] <- data.frame(table = nm, size = size_of(x),
    plain_fx = p_fx, plain_tree = p_tr, forkfx_fx = a_fx,
    forkfx_tree = a_tr, forktree_fx = b_fx, forktree_tree = b_tr)
}
res <- do.call(rbind, res); rownames(res) <- NULL
write.csv(res, file.path(out, 't2x_protocol2.csv'), row.names = FALSE)
print(t(sapply(split(res, res$size), function(d)
  round(sapply(d[-(1:2)], median), 2))))

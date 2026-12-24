# check_fork_cause.R
#
# Why does a fork slow FEXACT? FEXACT obtains its whole workspace on
# every call (R_alloc of iwkmax / 2 doubles, 800 KB at the default
# workspace of 2e5; fexact.c line 199) and writes into it. The
# hypothesis tested here: after a fork, the process's memory is shared
# copy-on-write with the child, so writing to freshly obtained pages
# is slow until they have been copied; a routine that allocates and
# writes a large buffer on each call pays this, one that does not,
# does not.
#
# Routines (fork_touch.cpp): touch_alloc(b) allocates b bytes with
# R_alloc and writes one byte per 4 KB; touch_small(b) does the same
# loop without allocating. Sizes 16 KB to 8 MB. FEXACT on a 3 x 3
# table at workspace 2e5 is the reference.
#
# Conditions, each timed in a PSOCK worker (median of 20 calls, seven
# repeats):
#   base    a worker that never forks
#   after   the worker forks a child that returns at once, then times
#   child   the timing runs inside a freshly forked child
#
# usage (from the package root):
#   ZZFISHER_LIB=<libdir> Rscript \
#     dev/scripts/timing/check_fork_cause.R
# Output (in ZZFISHER_BENCH_OUT): fork_cause.csv

suppressMessages(library(parallel))
here <- dirname(dirname(normalizePath(sub('--file=', '',
  grep('--file=', commandArgs(FALSE), value = TRUE)))))
source(file.path(here, 'rx2_setup.R'))
check_timing_env()
src <- file.path(here, 'timing', 'fork_touch.cpp')
cache <- file.path(tempdir(), 'forkbuild')
Sys.setenv(PKG_CXXFLAGS = '-O2')
Rcpp::sourceCpp(src, cacheDir = cache)   # compile once, here
setup <- function(cl) clusterCall(cl, function(src, cache) {
  Sys.setenv(PKG_CXXFLAGS = '-O2')
  suppressMessages(Rcpp::sourceCpp(src, cacheDir = cache))
  NULL
}, src, cache)
x3 <- matrix(c(2L, 0L, 1L, 1L, 3L, 1L, 1L, 0L, 3L), 3)
run <- function(cl, what, bytes, cond) {
  clusterCall(cl, function(what, bytes, cond, x3) {
    cf <- stats:::C_Fexact
    f <- switch(what,
      fexact = function() .Call(cf, x3, c(-1, 100, 0), 2e5, 30L),
      alloc = function() touch_alloc(bytes),
      small = function() touch_small(bytes))
    timing <- function() stats::median(
      microbenchmark::microbenchmark(f(), times = 20L)$time) / 1e3
    if (cond == 'after') {
      job <- parallel::mcparallel(TRUE)
      parallel::mccollect(job)
    }
    if (cond == 'child') {
      return(parallel::mccollect(parallel::mcparallel(timing()))[[1]])
    }
    timing()
  }, what, bytes, cond, x3)[[1]]
}
sizes <- c(16e3, 160e3, 800e3, 8e6)
jobs <- rbind(data.frame(what = 'fexact', bytes = 800e3),
  expand.grid(what = c('alloc', 'small'), bytes = sizes,
    stringsAsFactors = FALSE))
res <- list()
# base: a worker that never forks
w0 <- makePSOCKcluster(1)
invisible(setup(w0))
for (k in seq_len(nrow(jobs))) run(w0, jobs$what[k], jobs$bytes[k], 'base')
for (rep in 1:7) for (k in seq_len(nrow(jobs))) {
  res[[length(res) + 1L]] <- data.frame(jobs[k, ], cond = 'base',
    us = run(w0, jobs$what[k], jobs$bytes[k], 'base'))
}
stopCluster(w0)
# after and child: a second worker
w1 <- makePSOCKcluster(1)
invisible(setup(w1))
for (rep in 1:7) for (k in seq_len(nrow(jobs))) for (cond in c('after', 'child')) {
  res[[length(res) + 1L]] <- data.frame(jobs[k, ], cond = cond,
    us = run(w1, jobs$what[k], jobs$bytes[k], cond))
}
stopCluster(w1)
res <- do.call(rbind, res)
write.csv(res, file.path(out_dir, 'fork_cause.csv'), row.names = FALSE)
tab <- with(res, tapply(us, list(paste(what, bytes / 1e3, 'KB'), cond),
  stats::median))
print(round(tab[, c('base', 'after', 'child')], 2))
print(round(sweep(tab[, c('after', 'child')], 1, tab[, 'base'], '/'), 2))

# check_timer_state.R
#
# How the state of the timing process changes measured times, for
# raw FEXACT and two compiled kernels on one small table each. Three
# conditions, all without any change to the routine timed:
#
#   idle   the process sleeps for a stated time before the timing
#          (0 to 3 seconds), with and without an untimed warm-up of
#          20 ms; timed in a worker that never forks;
#   fork   the timing process forks (one child that returns at
#          once) immediately before each timing. The rows with
#          idle_s = 0 and warm = FALSE of the first condition are
#          the same timings in the process before it ever forked.
#          The effect on FEXACT is transient: seven timings per
#          routine made after a single fork had the medians of the
#          process that never forked (run of 2026-11-25).
#   child  the timing runs inside a freshly forked child of the
#          timing process, which returns the median. The m x 2
#          grid was timed this way until 2026-11-19.
#
# Each timing is the median of 20 replicates, as in the benchmarks;
# each condition is repeated 7 times and the rows are written out.
#
# Usage:
#   ZZFISHER_LIB=<libdir> Rscript \
#     dev/scripts/check_timer_state.R
# Output (in ZZFISHER_BENCH_OUT): rx2_timer_state.csv

suppressMessages(library(parallel))
here <- dirname(normalizePath(sub('^--file=', '',
  grep('^--file=', commandArgs(FALSE), value = TRUE))))
source(file.path(here, 'rx2_setup.R'))
check_timing_env()
timer <- makePSOCKcluster(1)
invisible(clusterCall(timer, function(lib) {
  suppressMessages(library(zzfisher, lib.loc = lib))
  NULL
}, pkg_lib))
x2 <- cbind(c(1L, 0L, 2L, 1L, 1L), c(1L, 2L, 0L, 1L, 1L))
x3 <- matrix(c(2L, 0L, 1L, 1L, 3L, 1L, 1L, 0L, 3L), 3)

# One timing in the worker; fork = TRUE forks the worker first, and
# child = TRUE takes the timing inside a forked child of it.
run <- function(routine, x, warm, fork, child = FALSE) {
  clusterCall(timer, function(routine, x, warm, fork, child) {
    cf <- stats:::C_Fexact
    ns <- asNamespace('zzfisher')
    k <- switch(routine,
      fexact = function(x) .Call(cf, x, c(-1, 100, 0), 2e5, 30L),
      network_rx2 = get('.rx2_net_sweep_cpp', ns),
      tree_rxc_dp = get('.rxc_tree_twocol_cpp', ns))
    f <- function() k(x)
    if (fork) {
      job <- parallel::mcparallel(TRUE)
      parallel::mccollect(job)
    }
    if (warm) {
      t0 <- proc.time()[['elapsed']]
      repeat {
        for (i in 1:50) f()
        if (proc.time()[['elapsed']] - t0 > 0.02) break
      }
    }
    timing <- function() stats::median(
      microbenchmark::microbenchmark(f(), times = 20L)$time) / 1e3
    if (child) {
      return(parallel::mccollect(parallel::mcparallel(timing()))[[1]])
    }
    timing()
  }, routine, x, warm, fork, child)[[1]]
}

routines <- c('fexact', 'network_rx2', 'tree_rxc_dp')
tab <- function(r) if (r == 'network_rx2') x2 else x3
for (r in routines) run(r, tab(r), TRUE, FALSE)
res <- list()
add <- function(...) res[[length(res) + 1L]] <<- data.frame(...)
for (idle in c(0, 0.01, 0.1, 1, 3)) for (rep in 1:7) for (r in routines) {
  for (warm in c(FALSE, TRUE)) {
    Sys.sleep(idle)
    add(condition = 'idle', idle_s = idle, routine = r, warm = warm,
      fork = FALSE, us = run(r, tab(r), warm, FALSE))
  }
}
# The fork comes last: after it the worker is no longer a process
# that has never forked.
for (rep in 1:7) for (r in routines) {
  add(condition = 'fork', idle_s = 0, routine = r, warm = FALSE,
    fork = TRUE, us = run(r, tab(r), FALSE, TRUE))
}
for (rep in 1:7) for (r in routines) {
  add(condition = 'child', idle_s = 0, routine = r, warm = FALSE,
    fork = TRUE, us = run(r, tab(r), FALSE, FALSE, child = TRUE))
}
stopCluster(timer)
res <- do.call(rbind, res)
write.csv(res, file.path(out_dir, 'rx2_timer_state.csv'), row.names = FALSE)
idle <- res[res$condition == 'idle', ]
print(round(with(idle, tapply(us, list(paste(routine,
  ifelse(warm, 'warm', 'cold')), idle_s), stats::median)), 2))
fk <- res[res$idle_s == 0 & !res$warm, ]
print(round(with(fk, tapply(us, list(routine, condition),
  stats::median)), 2))


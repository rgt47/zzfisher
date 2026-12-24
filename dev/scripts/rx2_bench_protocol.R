# rx2_bench_protocol.R
#
# Shared timing protocol of the r x 2 benchmarks, so that studies
# whose results are pooled are timed alike. Sourced, not run.
#
# 1. FEXACT workspace. FEXACT's fixed cost grows with its workspace
#    argument (fexact.c sizes its key arrays from it and resets them
#    to -9999 at entry and at every stage). Both studies therefore
#    time FEXACT at one stated workspace, FEX_WORKSPACE (default
#    2e5, the fisher.test default). A table on which that fails is
#    timed at the smallest of 2e6, 2e7, 2e8 that succeeds, and the
#    workspace used is recorded per table.
# 2. Process state. Small-table FEXACT times differ between a
#    process that has just forked and one that has not: timed in the
#    parent just after a fork, FEXACT measured about 18 microseconds
#    on small tables against about 4.5 without one (2026-11-24,
#    rxc_tree_profile/t2x_protocol2.R); the kernels
#    were unaffected. All timings are therefore taken by bench_med()
#    in one worker process (a PSOCK node) that never forks. The
#    parent forks a child only as a probe: one untimed run of the
#    slowest routine, which decides whether the table is kept
#    (timeout) and is then discarded. Revised 2026-11-25: until then
#    the timings ran in the parent, after its probes.
#    A process that has been idle also times slower for a while (on
#    this machine about twice as slow after one second, FEXACT and
#    the kernels alike), and the worker is idle during each probe.
#    Routines that are compared are therefore timed by bench_set():
#    an untimed warm-up of all of them, then one microbenchmark()
#    call with their replicates interleaved in random order, so that
#    they share whatever state the process is in.
# 3. Tables are drawn before any timing, because microbenchmark()
#    advances the RNG.
# 4. Every dropped table is logged with its reason.
#
# Environment variables:
#   ZZFISHER_LIB, ZZFISHER_BENCH_OUT   see rx2_setup.R
#   ZZFISHER_TREE   tree kernel to time: scan (default) or peak, the
#                   one timed before 2026-12-23
#   FEX_WORKSPACE   FEXACT workspace for timing (default 2e5)
#   BENCH_SMOKE     if 1, a tiny grid for checking the script only

source(file.path(here, "rx2_setup.R"))
check_timing_env()
library(zzfisher, lib.loc = pkg_lib)
suppressMessages({
  library(microbenchmark)
  library(parallel)
})

fex_workspace <- as.numeric(Sys.getenv("FEX_WORKSPACE", "2e5"))
tree_name <- match.arg(Sys.getenv("ZZFISHER_TREE", "scan"),
                       c("scan", "peak"))
tree_kernel <- get(c(scan = ".rx2_tree_scan_cpp",
                     peak = ".rx2_tree_peak_c")[[tree_name]],
                   asNamespace("zzfisher"))
bench_smoke <- identical(Sys.getenv("BENCH_SMOKE"), "1")

C_Fexact <- stats:::C_Fexact
fexact_raw <- function(xi, ws = fex_workspace) {
  .Call(C_Fexact, xi, c(-1, 100, 0), ws, 30L)
}

# Smallest workspace, starting at the stated one, at which FEXACT
# answers. Returns the p-value and the workspace used.
fexact_ws <- function(xi) {
  for (ws in unique(c(fex_workspace, 2e6, 2e7, 2e8))) {
    p <- tryCatch(fexact_raw(xi, ws), error = function(e) NULL)
    if (!is.null(p)) return(list(p = p, ws = ws))
  }
  list(p = NA_real_, ws = NA_real_)
}

# The timing worker. It gets the package, C_Fexact (a native symbol
# does not survive being sent) and, from bench_med(), the functions
# the calling script defines at top level and the stated workspace,
# so a closure sent for timing finds there the routines it finds
# here. No data are sent this way: a closure that looked a table up
# in the worker's global environment would fail, not time a stale
# one.
timer <- makePSOCKcluster(1)
invisible(clusterCall(timer, function(lib) {
  suppressMessages({
    library(zzfisher, lib.loc = lib)
    library(microbenchmark)
  })
  assign("C_Fexact", stats:::C_Fexact, envir = globalenv())
  NULL
}, pkg_lib))
timer_sent <- c("timer", "timer_sent", "C_Fexact")
timer_sync <- function() {
  g <- globalenv()
  new <- setdiff(ls(g, all.names = TRUE), timer_sent)
  send <- Filter(function(nm) {
    v <- get(nm, envir = g)
    is.function(v) || nm == "fex_workspace"
  }, new)
  if (length(send)) clusterExport(timer, send, envir = g)
  timer_sent <<- c(timer_sent, send)
}
timer_run <- function(f, reps) {
  tm <- microbenchmark::microbenchmark(f(), times = reps, unit = "s")
  stats::median(tm$time) / 1e9
}

# A closure made at top level would look its data up in the worker's
# global environment. Closures must be made inside a function, with
# any arguments they use forced, so that the data travel in their
# own frame.
timer_check <- function(fs) {
  for (f in fs) {
    if (identical(environment(f), globalenv())) {
      stop("timed closures must be created inside a function")
    }
  }
}

# Median time of f() in seconds, measured in the worker.
bench_med <- function(f, reps) {
  timer_check(list(f))
  timer_sync()
  clusterCall(timer, timer_run, f, reps)[[1]]
}

timer_run_set <- function(fs, reps) {
  t0 <- proc.time()[["elapsed"]]
  repeat {
    for (f in fs) f()
    if (proc.time()[["elapsed"]] - t0 > 0.02) break
  }
  # Each routine is called through one local name, so every timed
  # expression has the same form.
  for (nm in names(fs)) assign(nm, fs[[nm]])
  exprs <- lapply(names(fs), function(nm) call(nm))
  names(exprs) <- names(fs)
  tm <- microbenchmark::microbenchmark(list = exprs, times = reps,
    unit = "s", control = list(order = "random"))
  tapply(tm$time, tm$expr, stats::median)[names(fs)] / 1e9
}

# Median times in seconds of a named list of closures, interleaved
# in random order in the worker after an untimed warm-up of at least
# 20 ms (or one call of each, if that is longer).
bench_set <- function(fs, reps) {
  timer_check(fs)
  timer_sync()
  clusterCall(timer, timer_run_set, fs, reps)[[1]]
}

# Untimed probe in a forked child: TRUE if f() finishes within
# budget_s. Its elapsed time is not used.
probe_ok <- function(f, budget_s) {
  job <- mcparallel({
    f()
    TRUE
  })
  res <- mccollect(job, wait = FALSE, timeout = budget_s)
  if (is.null(res)) {
    tools::pskill(job$pid)
    tools::pskill(job$pid, tools::SIGKILL)
    suppressWarnings(try(mccollect(job), silent = TRUE))
    return(FALSE)
  }
  isTRUE(res[[1]])
}

write_session <- function(file) {
  ld <- tryCatch(system("uptime", intern = TRUE),
                 error = function(e) NA_character_)
  writeLines(c(
    paste("date:", format(Sys.time(), "%Y-%m-%d %H:%M %Z")),
    paste("R:", R.version.string),
    paste("platform:", R.version$platform),
    paste("zzfisher:", packageVersion("zzfisher", pkg_lib)),
    paste("tree kernel:", tree_name),
    paste("fexact workspace:", format(fex_workspace)),
    paste("load at start:", ld),
    paste("smoke:", bench_smoke)),
    file.path(out_dir, file))
}

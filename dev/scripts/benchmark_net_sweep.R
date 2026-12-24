# benchmark_net_sweep.R
#
# Wrapper-stripped benchmark of the state-sweep kernel
# .rx2_net_sweep_cpp against both a tree kernel
# (ZZFISHER_TREE) and raw FEXACT (the exact .Call that
# stats::fisher.test issues, with no R-level wrapper).
#
# Grid: equal row margins, m = 3..8, rho in {2, 3, 4, 5, 8, 10},
# 15 independently drawn tables per cell, per-table median
# timings, cell summaries by median ratio.
#
# Timing protocol (shared with benchmark_sweep_extension.R; see
# rx2_bench_protocol.R): FEXACT at one stated workspace
# (FEX_WORKSPACE, default 2e5), all timings in a worker process
# that never forks, a forked child only as an untimed timeout
# probe, tables drawn before any timing, and every dropped table
# logged with its reason. Revised 2026-11-19: the 2026-08 data were
# timed inside forked children, and the extension at workspace 2e6.
# Revised 2026-11-25: the 2026-11-19 data were timed in the parent
# just after each probe's fork, which inflated FEXACT's time on
# small tables; timing moved to the worker, with the routines of a
# table interleaved in one call (bench_set).
#
# Ratios reported with the sweep kernel in the denominator, so a
# value above 1 means the sweep kernel is faster:
#   ratio_vs_fexact = fexact_raw / sweep_raw
#   ratio_vs_tree   = tree_raw   / sweep_raw
#
# Usage (from the package root, on an idle machine):
#   R CMD INSTALL --preclean --no-docs --library=<libdir> .
#   ZZFISHER_LIB=<libdir> Rscript \
#     dev/scripts/benchmark_net_sweep.R
#
# Output (in ZZFISHER_BENCH_OUT, default dev/scripts/results):
#   net_sweep_benchmark.csv         cell summaries
#   net_sweep_benchmark_tables.csv  one row per drawn table
#   net_sweep_benchmark_session.txt machine, R, workspace, load
#
# pkgload::load_all() compiles with debug flags (-O0 -UNDEBUG),
# which slowed these kernels up to 16x while FEXACT sits in R's
# -O2 stats library; the protocol file refuses to run without an
# installed build.

here <- dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(here, "rx2_bench_protocol.R"))
ns <- asNamespace("zzfisher")
.rx2_net_sweep_cpp <- get(".rx2_net_sweep_cpp", ns)

set.seed(20260411)

rand_table <- function(m, rho) {
  R <- rep(rho, m)
  y <- vapply(R, function(ri) sample.int(ri + 1L, 1L) - 1L, integer(1))
  cbind(y, R - y)
}

ms <- c(3, 4, 5, 6, 7, 8)
rs <- c(2, 3, 4, 5, 8, 10)
N_TABLES <- 15L
if (bench_smoke) {
  ms <- c(3, 6)
  rs <- c(2, 8)
  N_TABLES <- 3L
}
grid <- expand.grid(m = ms, rho = rs)
budget_s <- 5

write_session("net_sweep_benchmark_session.txt")

tables <- lapply(seq_len(nrow(grid)), function(k)
  replicate(N_TABLES, rand_table(grid$m[k], grid$rho[k]),
            simplify = FALSE))

one_table <- function(dat) {
  na <- c(fexact_raw = NA_real_, tree_raw = NA_real_,
          sweep_raw = NA_real_)
  if (any(colSums(dat) == 0)) {
    return(list(t = na, ws = NA_real_, reason = "zero_column"))
  }
  # Integers for every routine: a double matrix would be converted
  # inside the timed calls of the kernels but not of FEXACT.
  storage.mode(dat) <- "integer"
  xi <- dat
  fx <- fexact_ws(xi)
  if (is.na(fx$p)) {
    return(list(t = na, ws = NA_real_, reason = "fexact_failed"))
  }
  ps <- .rx2_net_sweep_cpp(dat)
  if (abs(fx$p - ps) > 1e-12) {
    return(list(t = na, ws = fx$ws, reason = "disagree"))
  }
  if (!probe_ok(function() tree_kernel(dat), budget_s)) {
    return(list(t = na, ws = fx$ws, reason = "timeout"))
  }
  ws <- fx$ws
  probe <- bench_med(function() tree_kernel(dat), 1L)
  f_fexact <- function() fexact_raw(xi, ws)
  f_tree <- function() tree_kernel(dat)
  f_sweep <- function() .rx2_net_sweep_cpp(dat)
  # A fast tree is interleaved with the other two. A slow one gets
  # fewer replicates and is timed on its own; its time is far above
  # anything the state of the process changes.
  if (probe < 0.02) {
    tm <- bench_set(list(fexact_raw = f_fexact, tree_raw = f_tree,
                         sweep_raw = f_sweep), 20L)
  } else {
    tm <- bench_set(list(fexact_raw = f_fexact, sweep_raw = f_sweep),
                    20L)
    tm <- c(tm, tree_raw = bench_med(f_tree,
                                     if (probe < 0.2) 8L else 3L))
  }
  list(t = tm[c("fexact_raw", "tree_raw", "sweep_raw")],
       ws = ws, reason = "kept")
}

per_table <- list()
cell <- function(k) {
  outs <- lapply(tables[[k]], one_table)
  reasons <- vapply(outs, `[[`, "", "reason")
  wss <- vapply(outs, `[[`, 0, "ws")
  per_table[[k]] <<- data.frame(
    m = grid$m[k], rho = grid$rho[k], draw = seq_along(outs),
    reason = reasons, workspace = wss,
    do.call(rbind, lapply(outs, `[[`, "t")))
  drops <- c(n_drawn = length(outs),
             n_drop_zero = sum(reasons == "zero_column"),
             n_drop_fexact = sum(reasons == "fexact_failed"),
             n_drop_disagree = sum(reasons == "disagree"),
             n_drop_timeout = sum(reasons == "timeout"),
             n_ws_enlarged = sum(wss > fex_workspace, na.rm = TRUE),
             workspace = fex_workspace)
  keep <- reasons == "kept"
  if (!any(keep)) {
    return(c(n_tables = 0, ratio_vs_fexact = NA_real_,
             ratio_vs_tree = NA_real_,
             rf_q1 = NA_real_, rf_q3 = NA_real_,
             rt_q1 = NA_real_, rt_q3 = NA_real_,
             t_fexact_us = NA_real_, t_tree_us = NA_real_,
             t_sweep_us = NA_real_, drops))
  }
  r <- as.data.frame(do.call(rbind, lapply(outs[keep], `[[`, "t")))
  rf <- r$fexact_raw / r$sweep_raw
  rt <- r$tree_raw / r$sweep_raw
  c(n_tables = nrow(r),
    ratio_vs_fexact = stats::median(rf),
    ratio_vs_tree = stats::median(rt),
    rf_q1 = unname(stats::quantile(rf, 0.25)),
    rf_q3 = unname(stats::quantile(rf, 0.75)),
    rt_q1 = unname(stats::quantile(rt, 0.25)),
    rt_q3 = unname(stats::quantile(rt, 0.75)),
    t_fexact_us = 1e6 * stats::median(r$fexact_raw),
    t_tree_us = 1e6 * stats::median(r$tree_raw),
    t_sweep_us = 1e6 * stats::median(r$sweep_raw),
    drops)
}

vals <- vapply(seq_len(nrow(grid)), cell, numeric(17))
res <- cbind(grid, t(vals))

write.csv(res, file.path(out_dir, "net_sweep_benchmark.csv"),
          row.names = FALSE)
write.csv(do.call(rbind, per_table),
          file.path(out_dir, "net_sweep_benchmark_tables.csv"),
          row.names = FALSE)

ok <- !is.na(res$ratio_vs_fexact)
cat("\n=========== STATE-SWEEP KERNEL BENCHMARK ===========\n")
disp <- res[ok, c("m", "rho", "n_tables", "ratio_vs_fexact",
                  "ratio_vs_tree", "t_fexact_us", "t_sweep_us")]
disp$ratio_vs_fexact <- round(disp$ratio_vs_fexact, 2)
disp$ratio_vs_tree <- round(disp$ratio_vs_tree, 2)
disp$t_fexact_us <- round(disp$t_fexact_us, 1)
disp$t_sweep_us <- round(disp$t_sweep_us, 1)
print(disp, row.names = FALSE)

cat(sprintf("\nFEXACT workspace: %g   tables enlarged: %d\n",
            fex_workspace, sum(res$n_ws_enlarged)))
cat(sprintf("drops: zero column %d, FEXACT failed %d, ",
            sum(res$n_drop_zero), sum(res$n_drop_fexact)))
cat(sprintf("disagree %d, timeout %d\n",
            sum(res$n_drop_disagree), sum(res$n_drop_timeout)))
cat(sprintf("cells compared: %d   tables timed: %d\n",
            sum(ok), sum(res$n_tables[ok])))
cat(sprintf("median cell ratio vs raw FEXACT: %.2f\n",
            stats::median(res$ratio_vs_fexact[ok])))
cat(sprintf("median cell ratio vs tree      : %.2f\n",
            stats::median(res$ratio_vs_tree[ok])))
cat(sprintf("cells where sweep beats FEXACT : %d of %d\n",
            sum(res$ratio_vs_fexact[ok] > 1), sum(ok)))
cat(sprintf("cells where sweep beats tree   : %d of %d\n",
            sum(res$ratio_vs_tree[ok] > 1), sum(ok)))
cat(sprintf("\nWrote net_sweep_benchmark.csv to %s\n", out_dir))
stopCluster(timer)

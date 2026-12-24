# benchmark_sweep_extension.R
#
# Extends the sweep-vs-FEXACT grid beyond the manuscript's
# m = 3..8, rho = 2..10 to m = 9, 10 and rho = 12, to test
# whether the declining ratio trend of the manuscript figure
# extrapolates to a crossover. Within-run ratios only (each
# table's FEXACT and sweep timings taken back to back).
#
# Timing protocol: shared with benchmark_net_sweep.R through
# rx2_bench_protocol.R (one stated FEXACT workspace, default 2e5;
# timing in a worker that never forks; tables drawn before timing;
# drops logged).
# Revised 2026-11-19: the 2026-08 data timed FEXACT at workspace
# 2e6 here but at 2e5 in the main grid, which inflated the
# small-margin ratios of this study relative to the main grid.
# Revised 2026-11-25: FEXACT and the sweep kernel are timed
# interleaved in the protocol's worker process (bench_set), as in
# the main grid.
#
# Usage (from the package root, on an idle machine):
#   R CMD INSTALL --preclean --no-docs --library=<libdir> .
#   ZZFISHER_LIB=<libdir> Rscript \
#     dev/scripts/benchmark_sweep_extension.R
#
# Output (in ZZFISHER_BENCH_OUT, default dev/scripts/results):
#   net_sweep_extension.csv          cell summaries
#   net_sweep_extension_tables.csv   one row per drawn table
#   net_sweep_extension_session.txt  machine, R, workspace, load

here <- dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(here, "rx2_bench_protocol.R"))
sweep_int <- get(".rx2_net_sweep_cpp", asNamespace("zzfisher"))

set.seed(20260411)
rand_table <- function(m, rho) {
  y <- vapply(rep(rho, m), function(ri) sample.int(ri + 1L, 1L) - 1L,
              integer(1))
  cbind(y, rho - y)
}

cells <- rbind(
  expand.grid(m = c(9, 10), rho = c(2, 4, 6, 8, 10, 12)),
  data.frame(m = 8, rho = 12))
N_TABLES <- 15L
if (bench_smoke) {
  cells <- data.frame(m = c(9, 10), rho = c(2, 12))
  N_TABLES <- 3L
}

write_session("net_sweep_extension_session.txt")

tables <- lapply(seq_len(nrow(cells)), function(k)
  replicate(N_TABLES, rand_table(cells$m[k], cells$rho[k]),
            simplify = FALSE))

# The closures are made inside a function, with its arguments
# forced, so that they carry the table with them to the timing
# worker (see bench_set). An unforced argument would be sent as a
# promise and looked up in the worker.
time_pair <- function(xi, dat, ws) {
  force(xi)
  force(dat)
  force(ws)
  bench_set(list(fexact = function() fexact_raw(xi, ws),
                 sweep = function() sweep_int(dat)), 15L)
}

rows <- list()
per_table <- list()
for (k in seq_len(nrow(cells))) {
  m <- cells$m[k]
  rho <- cells$rho[k]
  rf <- c()
  t_fx <- c()
  t_sw <- c()
  reasons <- character(0)
  wss <- numeric(0)
  for (dat in tables[[k]]) {
    storage.mode(dat) <- "integer"
    if (any(colSums(dat) == 0)) {
      reasons <- c(reasons, "zero_column")
      wss <- c(wss, NA_real_)
      next
    }
    xi <- dat
    fx <- fexact_ws(xi)
    if (is.na(fx$p)) {
      reasons <- c(reasons, "fexact_failed")
      wss <- c(wss, NA_real_)
      next
    }
    stopifnot(abs(fx$p - sweep_int(dat)) < 1e-11)
    ws <- fx$ws
    tm <- time_pair(xi, dat, ws)
    rf <- c(rf, tm[["fexact"]] / tm[["sweep"]])
    t_fx <- c(t_fx, tm[["fexact"]])
    t_sw <- c(t_sw, tm[["sweep"]])
    reasons <- c(reasons, "kept")
    wss <- c(wss, ws)
  }
  per_table[[k]] <- data.frame(m = m, rho = rho,
                               draw = seq_along(reasons),
                               reason = reasons, workspace = wss)
  rows[[k]] <- data.frame(
    m = m, rho = rho, n_tables = length(rf),
    ratio = median(rf), q1 = unname(quantile(rf, .25)),
    q3 = unname(quantile(rf, .75)),
    t_fexact_us = 1e6 * median(t_fx), t_sweep_us = 1e6 * median(t_sw),
    n_drawn = length(reasons),
    n_drop_zero = sum(reasons == "zero_column"),
    n_drop_fexact = sum(reasons == "fexact_failed"),
    n_ws_enlarged = sum(wss > fex_workspace, na.rm = TRUE),
    workspace = fex_workspace)
  cat(sprintf(
    "m=%2d rho=%2d  n=%2d  median ratio %.2f  IQR [%.2f, %.2f]\n",
    m, rho, length(rf), median(rf),
    quantile(rf, .25), quantile(rf, .75)))
}
res <- do.call(rbind, rows)
write.csv(res, file.path(out_dir, "net_sweep_extension.csv"),
          row.names = FALSE)
write.csv(do.call(rbind, per_table),
          file.path(out_dir, "net_sweep_extension_tables.csv"),
          row.names = FALSE)
cat("FEXACT workspace:", fex_workspace,
    "  tables enlarged:", sum(res$n_ws_enlarged), "\n")
cat("min cell median:", min(res$ratio), "\n")
stopCluster(timer)

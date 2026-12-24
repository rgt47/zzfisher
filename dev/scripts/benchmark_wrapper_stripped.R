# benchmark_wrapper_stripped.R
#
# Isolates the algorithmic comparison from R-level wrapper overhead.
#
# Both stats::fisher.test() and tree_memo_c() carry R-level
# overhead unrelated to the enumeration: fisher.test() performs
# argument validation, margin checks, and htest construction
# before reaching FEXACT, and tree_memo_c() constructs an htest
# object on return. This driver measures the underlying routines
# directly:
#
#   fexact_raw : .Call(C_Fexact, x, c(-1, 100, 0), workspace, 30),
#                the invocation stats::fisher.test uses, with no
#                wrapper, at FEX_WORKSPACE (default 2e5, the
#                fisher.test default).
#   tree_raw   : .rx2_tree_peak_c(xi), the compiled kernel with no
#                htest construction.
#
# Both wrapper-inclusive and wrapper-stripped ratios are reported.
# The wrapper-inclusive ratio is what an R user experiences; the
# wrapper-stripped ratio is what the algorithms cost.
#
# Timing protocol (rx2_bench_protocol.R, shared with the 04 and 05
# manuscripts' other scripts). Revised 2026-11-19: the 2026-08 data
# were timed inside forked children; a forked child is now used
# only as an untimed timeout probe. Revised 2026-11-25: all timings
# run in the protocol's worker process, which never forks, with the
# four calls of a table interleaved in one call (bench_set); FEXACT
# timed inside a forked child, or in the parent just after a fork,
# measured 5 to 7 times slower on small tables. Tables are drawn
# before any timing. Because the
# forked children never advanced the parent's random stream, the
# revised script draws the same tables as the stored run
# (verify_study_exclusions.R checks this). Every drawn table is
# logged with its reason for being kept or dropped, and the
# traversal's p-value is checked against FEXACT and recorded.
#
# Usage (from the package root, on an idle machine):
#   R CMD INSTALL --preclean --no-docs --library=<libdir> .
#   ZZFISHER_LIB=<libdir> Rscript \
#     dev/scripts/benchmark_wrapper_stripped.R
#
# Output (in ZZFISHER_BENCH_OUT, default dev/scripts/results):
#   manuscript_wrapper_stripped.csv          cell summaries
#   manuscript_wrapper_stripped_tables.csv   one row per drawn table
#   manuscript_wrapper_stripped_session.txt  machine, R, load

here <- dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(here, "rx2_bench_protocol.R"))
ns <- asNamespace("zzfisher")
tree_memo_c <- get("tree_memo_c", ns)
.rx2_tree_peak_c <- get(".rx2_tree_peak_c", ns)

set.seed(20260411)

rand_table <- function(m, rho) {
  R <- rep(rho, m)
  y <- vapply(R, function(ri) sample.int(ri + 1L, 1L) - 1L, integer(1))
  cbind(y, R - y)
}

ms <- c(3, 4, 5, 6, 7, 8)
rs <- c(2, 3, 4, 5, 8, 10)
# One draw per (m, rho) cell would confound the margin effect with
# the position of the observed table relative to the mode.
N_TABLES <- 15L
if (bench_smoke) {
  ms <- c(3, 6)
  rs <- c(2, 8)
  N_TABLES <- 3L
}
grid <- expand.grid(m = ms, rho = rs)
budget_s <- 5

write_session("manuscript_wrapper_stripped_session.txt")

tables <- lapply(seq_len(nrow(grid)), function(k)
  replicate(N_TABLES, rand_table(grid$m[k], grid$rho[k]),
            simplify = FALSE))

na_t <- c(fisher_wrapped = NA_real_, fexact_raw = NA_real_,
          tree_wrapped = NA_real_, tree_raw = NA_real_)

one_table <- function(dat) {
  out <- list(t = na_t, d_tree = NA_real_, reason = "kept")
  if (any(colSums(dat) == 0)) {
    out$reason <- "zero_column"
    return(out)
  }
  xi <- dat
  storage.mode(xi) <- "integer"
  pw <- tryCatch(fisher.test(dat)$p.value, error = function(e) NA_real_)
  pr <- tryCatch(fexact_raw(xi), error = function(e) NA_real_)
  if (is.na(pw) || is.na(pr)) {
    out$reason <- "fexact_failed"
    return(out)
  }
  if (abs(pw - pr) > 1e-12) {
    out$reason <- "raw_call_disagrees"
    return(out)
  }
  if (!probe_ok(function() .rx2_tree_peak_c(xi), budget_s)) {
    out$reason <- "timeout"
    return(out)
  }
  out$d_tree <- abs(.rx2_tree_peak_c(xi) - pr) / pr
  probe <- bench_med(function() .rx2_tree_peak_c(xi), 1L)
  reps <- if (probe < 0.02) 20L else if (probe < 0.2) 8L else 3L
  fs <- list(
    fisher_wrapped = function() fisher.test(dat)$p.value,
    fexact_raw     = function() fexact_raw(xi),
    tree_wrapped   = function() tree_memo_c(dat)$p.value,
    tree_raw       = function() .rx2_tree_peak_c(xi))
  # A fast tree is interleaved with FEXACT. A slow one gets fewer
  # replicates and is timed apart from it; its time is far above
  # anything the state of the process changes.
  if (probe < 0.02) {
    tm <- bench_set(fs, 20L)
  } else {
    tm <- c(bench_set(fs[c("fisher_wrapped", "fexact_raw")], 20L),
            bench_set(fs[c("tree_wrapped", "tree_raw")], reps))
  }
  out$t <- tm[names(na_t)]
  out
}

per_table <- list()
cell <- function(k) {
  outs <- lapply(tables[[k]], one_table)
  reasons <- vapply(outs, `[[`, "", "reason")
  d_tree <- vapply(outs, `[[`, 0, "d_tree")
  per_table[[k]] <<- data.frame(
    m = grid$m[k], rho = grid$rho[k], draw = seq_along(outs),
    reason = reasons, d_tree_fexact = d_tree,
    do.call(rbind, lapply(outs, `[[`, "t")))
  drops <- c(n_drawn = length(outs),
             n_drop_zero = sum(reasons == "zero_column"),
             n_drop_fexact = sum(reasons == "fexact_failed"),
             n_drop_disagree = sum(reasons == "raw_call_disagrees"),
             n_drop_timeout = sum(reasons == "timeout"),
             max_d_tree_fexact = suppressWarnings(
               max(d_tree, na.rm = TRUE)),
             workspace = fex_workspace)
  keep <- reasons == "kept"
  if (!any(keep)) {
    return(c(n_tables = 0, ratio_wrapped = NA_real_,
             ratio_stripped = NA_real_, rw_q1 = NA_real_,
             rw_q3 = NA_real_, rs_q1 = NA_real_, rs_q3 = NA_real_,
             ovh_fisher = NA_real_, ovh_tree = NA_real_, drops))
  }
  r <- as.data.frame(do.call(rbind, lapply(outs[keep], `[[`, "t")))
  rw <- r$fisher_wrapped / r$tree_wrapped
  rs <- r$fexact_raw / r$tree_raw
  c(n_tables = nrow(r),
    ratio_wrapped = stats::median(rw), ratio_stripped = stats::median(rs),
    rw_q1 = unname(stats::quantile(rw, 0.25)),
    rw_q3 = unname(stats::quantile(rw, 0.75)),
    rs_q1 = unname(stats::quantile(rs, 0.25)),
    rs_q3 = unname(stats::quantile(rs, 0.75)),
    ovh_fisher = stats::median(r$fisher_wrapped - r$fexact_raw),
    ovh_tree = stats::median(r$tree_wrapped - r$tree_raw),
    drops)
}

vals <- vapply(seq_len(nrow(grid)), cell, numeric(16))
res <- cbind(grid, t(vals))

write.csv(res, file.path(out_dir, "manuscript_wrapper_stripped.csv"),
          row.names = FALSE)
write.csv(do.call(rbind, per_table),
          file.path(out_dir, "manuscript_wrapper_stripped_tables.csv"),
          row.names = FALSE)

ok <- !is.na(res$ratio_stripped)
cat("\n=========== WRAPPER-STRIPPED COMPARISON ===========\n")
disp <- res[ok, c("m", "rho", "n_tables", "ratio_wrapped", "ratio_stripped")]
disp$ratio_wrapped <- round(disp$ratio_wrapped, 2)
disp$ratio_stripped <- round(disp$ratio_stripped, 2)
print(disp, row.names = FALSE)

cat(sprintf("\ndrops: zero column %d, FEXACT failed %d, ",
            sum(res$n_drop_zero), sum(res$n_drop_fexact)))
cat(sprintf("raw call disagrees %d, timeout %d\n",
            sum(res$n_drop_disagree), sum(res$n_drop_timeout)))
cat(sprintf("max relative |tree - FEXACT| on kept tables: %.2e\n",
            max(res$max_d_tree_fexact[ok])))
cat(sprintf("cells compared: %d   tables timed: %d\n",
            sum(ok), sum(res$n_tables[ok])))
cat(sprintf("median cell ratio  wrapper-inclusive: %.2f\n",
            stats::median(res$ratio_wrapped[ok])))
cat(sprintf("median cell ratio  wrapper-stripped : %.2f\n",
            stats::median(res$ratio_stripped[ok])))
cat(sprintf("cells where tree wins, wrapped  : %d of %d\n",
            sum(res$ratio_wrapped[ok] > 1), sum(ok)))
cat(sprintf("cells where tree wins, stripped : %d of %d\n",
            sum(res$ratio_stripped[ok] > 1), sum(ok)))
cat(sprintf("\nmedian R-level overhead, fisher.test: %.1f us\n",
            1e6 * stats::median(res$ovh_fisher[ok])))
cat(sprintf("median R-level overhead, tree kernel: %.1f us\n",
            1e6 * stats::median(res$ovh_tree[ok])))
cat(sprintf("\nWrote manuscript_wrapper_stripped.csv to %s\n", out_dir))

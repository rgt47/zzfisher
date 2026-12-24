# benchmark_workspace_fallback.R
#
# Quantifies the cost of the manuscript's workspace-robustness claim.
#
# stats::fisher.test() aborts with the FEXACT 'LDSTP too small'
# error on some moderate tables at its default workspace, while
# the tree kernel (ZZFISHER_TREE) completes them. A user can instead
# enlarge the workspace. This driver locates the failing tables, then for each
# one reports
#   - the run time of the tree kernel,
#   - the run time of fisher.test() at the smallest workspace on
#     the grid below that succeeds,
#   - that workspace,
# so that the fallback can be weighed against the tuning remedy.
# Both sides are timed wrapper-inclusive (fisher.test against
# exact_test()), as a user would call them.
#
# Revised 2026-11-19 (protocol of rx2_bench_protocol.R):
#   - all tables are drawn before any timing; microbenchmark()
#     advances the random stream, so the earlier version's later
#     tables depended on the timing calls, and the revised draw
#     will not reproduce the stored 145 tables;
#   - a table that still fails at the largest workspace (2e8) is
#     now written to the output with min_workspace NA and no
#     timing, instead of being skipped uncounted;
#   - the traversal's p-value is checked against fisher.test's in
#     relative terms, not only in absolute terms.
# Revised 2026-11-25: the two-column network routine
# (net_sweep, also wrapper-inclusive) is timed beside the other
# two, interleaved in the same call, and its p-value is checked; the
# study moves to the m x 2 paper, which is about that routine.
#
# Usage (from the package root, on an idle machine):
#   R CMD INSTALL --preclean --no-docs --library=<libdir> .
#   ZZFISHER_LIB=<libdir> Rscript \
#     dev/scripts/benchmark_workspace_fallback.R
#
# Output (in ZZFISHER_BENCH_OUT, default dev/scripts/results):
#   manuscript_workspace_fallback.csv
#   manuscript_workspace_fallback_session.txt

here <- dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(here, "rx2_bench_protocol.R"))
# Both through exact_test(), so that their R overhead is the same.
tree_method <- paste0("tree_", tree_name)
tree_p <- eval(bquote(function(x) {
  exact_test(x, method = .(tree_method))$p.value
}))
sweep_p <- function(x) exact_test(x, method = "net_sweep")$p.value

set.seed(20260802)

rand_table <- function(m) {
  R <- sample(2:30, m, replace = TRUE)
  y <- vapply(R, function(ri) sample.int(ri + 1L, 1L) - 1L, integer(1))
  cbind(y, R - y)
}

WS_GRID <- c(2e5, 4e5, 1e6, 2e6, 5e6, 1e7, 2e7, 5e7, 1e8, 2e8)

min_workspace <- function(dat) {
  for (w in WS_GRID) {
    ok <- tryCatch({ fisher.test(dat, workspace = w); TRUE },
                   error = function(e) FALSE)
    if (ok) return(w)
  }
  NA_real_
}

write_session("manuscript_workspace_fallback_session.txt")

n_per_m <- if (bench_smoke) 20L else 200L
drawn <- list()
for (m in 2:7) for (i in seq_len(n_per_m)) {
  drawn[[length(drawn) + 1L]] <- list(m = m, dat = rand_table(m))
}

# Both calls of a table are timed interleaved in the protocol's
# worker (bench_set). The closures are made inside a function, with
# its arguments forced, so that they carry the table with them.
time_pair <- function(dat, w_min) {
  force(dat)
  force(w_min)
  bench_set(list(
    tree = function() tree_p(dat),
    sweep = function() sweep_p(dat),
    fisher = function() fisher.test(dat, workspace = w_min)$p.value), 5L)
}

rows <- list()
n_zero <- 0L
n_default_ok <- 0L
for (d in drawn) {
  dat <- d$dat
  if (any(colSums(dat) == 0)) {
    n_zero <- n_zero + 1L
    next
  }
  def_ok <- tryCatch({ fisher.test(dat); TRUE }, error = function(e) FALSE)
  if (def_ok) {
    n_default_ok <- n_default_ok + 1L
    next
  }
  w_min <- min_workspace(dat)
  row <- data.frame(
    m = d$m, n = sum(dat), max_margin = max(rowSums(dat)),
    tree_sec = NA_real_, fisher_sec = NA_real_, ratio = NA_real_,
    min_workspace = w_min, abs_diff = NA_real_, rel_diff = NA_real_,
    sweep_sec = NA_real_, ratio_sweep = NA_real_,
    rel_diff_sweep = NA_real_)
  if (!is.na(w_min)) {
    p_tree <- tree_p(dat)
    p_fish <- fisher.test(dat, workspace = w_min)$p.value
    tm <- time_pair(dat, w_min)
    row$tree_sec <- tm[["tree"]]
    row$fisher_sec <- tm[["fisher"]]
    row$ratio <- row$fisher_sec / row$tree_sec
    row$abs_diff <- abs(p_tree - p_fish)
    row$rel_diff <- row$abs_diff / p_fish
    row$sweep_sec <- tm[["sweep"]]
    row$ratio_sweep <- row$fisher_sec / row$sweep_sec
    row$rel_diff_sweep <- abs(sweep_p(dat) - p_fish) / p_fish
  }
  rows[[length(rows) + 1L]] <- row
}

fb <- do.call(rbind, rows)
stopifnot(nrow(fb) > 0)

write.csv(fb, file.path(out_dir, "manuscript_workspace_fallback.csv"),
          row.names = FALSE)

ok <- !is.na(fb$min_workspace)
cat("\n=========== WORKSPACE FALLBACK COST ===========\n")
cat(sprintf("tables drawn: %d; empty column %d; default succeeds %d\n",
            length(drawn), n_zero, n_default_ok))
cat(sprintf("tables where the default workspace fails: %d\n", nrow(fb)))
cat(sprintf("  of which still failing at 2e8 (not timed): %d\n",
            sum(!ok)))
cat(sprintf("  by m: %s\n",
            paste(sprintf("m=%d:%d", as.integer(names(table(fb$m))),
                          as.integer(table(fb$m))), collapse = "  ")))
if (any(ok)) {
  cat("\nsmallest workspace that succeeds (multiple of default 2e5):\n")
  print(table(fb$min_workspace[ok] / 2e5))
  cat(sprintf("\nratio fisher/tree: median %.3f   min %.3f   max %.3f\n",
              stats::median(fb$ratio[ok]), min(fb$ratio[ok]),
              max(fb$ratio[ok])))
  cat(sprintf("tables where the tree kernel is faster: %d of %d\n",
              sum(fb$ratio[ok] > 1), sum(ok)))
  cat(sprintf("max relative |p_tree - p_fisher|: %.3e\n",
              max(fb$rel_diff[ok])))
}
cat(sprintf("\nWrote manuscript_workspace_fallback.csv to %s\n", out_dir))

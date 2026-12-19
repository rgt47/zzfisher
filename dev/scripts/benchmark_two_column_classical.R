# benchmark_two_column_classical.R
#
# The one two-column problem of the classical Mehta and Patel
# (1983) Table 1 suite. Their smallest problem, mp1, is 2 x 9;
# transposed it is 9 x 2, and so belongs to the family this
# manuscript studies. We time the three routines that can be
# asked for that p-value, with R-level overhead stripped from
# every side, and record the agreement among them.
#
# Timing protocol: rx2_bench_protocol.R. FEXACT runs at one stated
# workspace (FEX_WORKSPACE, default 2e5, the fisher.test default).
# Revised 2026-11-19: the earlier version called FEXACT at 2e6,
# which roughly doubled its time on this table relative to the
# default used everywhere else in the manuscript.
# Revised 2026-11-25: the three routines are timed interleaved in
# the protocol's worker process (bench_set).
#
# Usage (from the inner repo root, on an idle machine):
#   R CMD INSTALL --preclean --no-docs --library=<libdir> .
#   FISHER_O2_LIB=<libdir> Rscript \
#     analysis/scripts/benchmark_two_column_classical.R
#
# Output (in BENCH_OUT_DIR, default analysis/data/derived_data):
#   two_column_classical.csv
#   two_column_classical_session.txt

source(file.path("analysis", "scripts", "rx2_bench_protocol.R"))
ns <- asNamespace("fisherexacttestrx2")
sweep_k <- get(".rx2_net_sweep_cpp", ns)
tree_k <- get(".rx2_tree_memo_c", ns)

write_session("two_column_classical_session.txt")
reps <- if (bench_smoke) 3L else 25L

# mp1 of Mehta and Patel (1983), Table 1, and its transpose.
mp1 <- matrix(c(1, 1, 1, 0, 0, 0, 1, 3, 3,
                4, 4, 4, 4, 4, 4, 4, 1, 1), nrow = 2, byrow = TRUE)
storage.mode(mp1) <- "integer"
tp <- t(mp1)
storage.mode(tp) <- "integer"

p_fexact <- fexact_raw(mp1)
p_sweep <- sweep_k(tp)
p_tree <- tree_k(tp)
p_r <- fisher.test(mp1)$p.value

# Made inside a function so that the closures carry the tables to
# the timing worker.
time_three <- function(mp1, tp) {
  force(mp1)
  force(tp)
  1e6 * bench_set(list(fexact = function() fexact_raw(mp1),
                       sweep = function() sweep_k(tp),
                       tree = function() tree_k(tp)), reps)
}
tm <- time_three(mp1, tp)
t_fexact <- tm[["fexact"]]
t_sweep <- tm[["sweep"]]
t_tree <- tm[["tree"]]

res <- data.frame(
  label = "mp1",
  m = nrow(tp), c = ncol(tp), n = sum(tp),
  row_margins = paste(rowSums(tp), collapse = " "),
  col_margins = paste(colSums(tp), collapse = " "),
  p_published = "0.0680",          # printed so in the source, p. 431
  p_fexact = p_fexact, p_sweep = p_sweep, p_tree = p_tree,
  p_fisher_test = p_r,
  spread = max(c(p_fexact, p_sweep, p_tree, p_r)) -
           min(c(p_fexact, p_sweep, p_tree, p_r)),
  fexact_workspace = fex_workspace,
  t_fexact_us = t_fexact, t_sweep_us = t_sweep,
  t_tree_us = t_tree,
  ratio_sweep = t_fexact / t_sweep,
  ratio_tree = t_fexact / t_tree)

write.csv(res, file.path(out_dir, "two_column_classical.csv"),
          row.names = FALSE)

cat("\n===== THE CLASSICAL TWO-COLUMN PROBLEM =====\n")
cat(sprintf("mp1 transposed: %d x %d, n = %d\n", res$m, res$c, res$n))
cat(sprintf("  row margins %s;  column margins %s\n",
            res$row_margins, res$col_margins))
cat(sprintf("p published %s; agreement among all four routes %.2e\n",
            res$p_published, res$spread))
cat(sprintf("FEXACT      %8.1f us   (workspace %g)\n", res$t_fexact_us,
            fex_workspace))
cat(sprintf("aggregation %8.1f us   (FEXACT/routine %.2f)\n",
            res$t_sweep_us, res$ratio_sweep))
cat(sprintf("enumeration %8.1f us   (FEXACT/routine %.2f)\n",
            res$t_tree_us, res$ratio_tree))
cat(sprintf("\nWrote two_column_classical.csv to %s\n", out_dir))

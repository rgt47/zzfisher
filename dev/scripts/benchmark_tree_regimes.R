# benchmark_tree_regimes.R
#
# Where is the tree traversal the fastest exact m x 2 routine?
# Earlier benchmarks used equal row margins only. This one varies
# the table characteristics that the classical timing literature
# (Mehta-Patel 1983, Clarkson-Fan-Joe 1993, Requena-Martin Ciudad
# 2006) tabulates CPU time against:
#
#   m      number of rows                  3, 4, 6, 8
#   rho    mean row total                  5, 20
#   het    row-total heterogeneity         equal, moderate (max/min
#                                          about 4), dominant (one
#                                          row holds half of n)
#   pi     column split c1 / n (expected)  0.5, 0.15
#   design observed table                  null (common success
#                                          probability pi) or
#                                          associated (probability
#                                          rising linearly across
#                                          rows around pi)
#
# Five tables per cell. Three routines, timed through their compiled
# entry points and interleaved within one microbenchmark call:
# .rx2_tree_memo_c (tree), .rx2_net_sweep_cpp (two-column network
# specialization), and FEXACT through the same .Call that
# stats::fisher.test issues.
#
# Timing requires an optimized build (see benchmark_net_sweep.R):
#   R CMD INSTALL --preclean --no-docs --library=<libdir> .
#   FISHER_O2_LIB=<libdir> Rscript analysis/scripts/benchmark_tree_regimes.R
#
# Output: analysis/data/derived_data/tree_regimes.csv (one row per
# table), with the R version and platform in each row.

# Revised 2026-11-19: the build check, BENCH_OUT_DIR, BENCH_SMOKE
# and the session file now come from rx2_bench_protocol.R, and the
# traversal's relative disagreement with fisher.test at workspace
# 2e8 is recorded per table (d_tree), not only gated at 1e-8.
# FEXACT is timed at the fisher.test default workspace (2e5);
# tables on which it fails there are recorded with t_fexact NA.
source(file.path("analysis", "scripts", "rx2_bench_protocol.R"))
write_session("tree_regimes_session.txt")
ns <- asNamespace("fisherexacttestrx2")
tree <- get(".rx2_tree_memo_c", ns)
sweep <- get(".rx2_net_sweep_cpp", ns)
C_Fexact <- stats:::C_Fexact
fexact <- function(x) .Call(C_Fexact, x, c(-1, 100, 0), 2e5, 30L)

set.seed(20261118)

row_totals <- function(m, rho, het) {
  tot <- m * rho
  r <- switch(het,
    equal = rep(rho, m),
    moderate = {
      w <- 4^(seq(0, 1, length.out = m))
      pmax(1, round(tot * w / sum(w)))
    },
    dominant = c(round(tot / 2), rep(max(1, round(tot / 2 / (m - 1))),
                                     m - 1)))
  as.integer(r)
}

draw_table <- function(r, pi, design) {
  m <- length(r)
  p <- if (design == "null") rep(pi, m) else
    pmin(0.95, pmax(0.02, pi * seq(0.4, 1.6, length.out = m)))
  repeat {
    y <- rbinom(m, r, p)
    x <- cbind(y, r - y)
    storage.mode(x) <- "integer"
    if (all(colSums(x) > 0)) return(x)
  }
}

# Revised 2026-11-26: the three routines are timed with bench_set() of
# rx2_bench_protocol.R, interleaved in random order after a warm-up in
# a worker process that never forks; until then they were interleaved
# in this process without a warm-up.
time_three <- function(x) {
  force(x)
  t1 <- system.time(for (i in 1:5) tree(x))[["elapsed"]] / 5
  reps <- if (t1 > 0.2) 3L else if (t1 > 0.01) 7L else 31L
  fx_ok <- !inherits(try(fexact(x), silent = TRUE), "try-error")
  fs <- list(tree = function() tree(x), sweep = function() sweep(x))
  if (fx_ok) fs$fexact <- function() fexact(x)
  med <- bench_set(fs, reps)
  c(tree = med[["tree"]], sweep = med[["sweep"]],
    fexact = if (fx_ok) med[["fexact"]] else NA_real_)
}

grid <- expand.grid(m = c(3, 4, 6, 8), rho = c(5, 20),
                    het = c("equal", "moderate", "dominant"),
                    pi = c(0.5, 0.15), design = c("null", "associated"),
                    stringsAsFactors = FALSE)
n_rep <- 5L
if (bench_smoke) {
  grid <- grid[grid$m == 3 & grid$het == "equal", ]
  n_rep <- 2L
}
# All tables are drawn before any timing: microbenchmark() advances
# the random stream, so drawing inside the timing loop (as the
# 2026-11-18 run did) made later tables depend on earlier timings.
drawn <- lapply(seq_len(nrow(grid)), function(g) {
  r <- row_totals(grid$m[g], grid$rho[g], grid$het[g])
  replicate(n_rep, draw_table(r, grid$pi[g], grid$design[g]),
            simplify = FALSE)
})
rows <- list()
for (g in seq_len(nrow(grid))) {
  cfg <- grid[g, ]
  r <- row_totals(cfg$m, cfg$rho, cfg$het)
  for (rep in seq_len(n_rep)) {
    x <- drawn[[g]][[rep]]
    ref <- fisher.test(x, workspace = 2e8)$p.value
    p_tree <- tree(x)
    d_tree <- abs(p_tree - ref) / ref
    stopifnot(d_tree <= 1e-8)
    tm <- time_three(x)
    rows[[length(rows) + 1L]] <- data.frame(
      cfg, rep = rep, n = sum(r), c1 = min(colSums(x)),
      r_max = max(r), r_min = min(r), p = ref, d_tree = d_tree,
      t_tree = tm[["tree"]], t_sweep = tm[["sweep"]],
      t_fexact = tm[["fexact"]],
      r_version = paste(R.version$major, R.version$minor, sep = "."),
      platform = R.version$platform
    )
  }
  cat(sprintf("cell %d/%d done\n", g, nrow(grid)))
}
res <- do.call(rbind, rows)
write.csv(res, file.path(out_dir, "tree_regimes.csv"), row.names = FALSE)
cat("max relative |tree - fisher.test(workspace = 2e8)|:",
    format(max(res$d_tree), digits = 3), "\n")
cat("Wrote", nrow(res), "rows to", file.path(out_dir, "tree_regimes.csv"),
    "\n")
stopCluster(timer)

# Paper G, step 3: paper-grade timings of the exact G^2 test, with the
# timing protocol of paper E (analysis/scripts/rx2_bench_protocol.R):
# an R CMD INSTALL build, all timings in one worker process that never
# forks, an untimed probe in a forked child to drop tables that exceed
# the budget, and the routines of each table interleaved in random
# order in one microbenchmark call after a warm-up.
#
# Routines per table (all from the installed package):
#   g2      .rxc_net_g2_cpp(x): G^2 with version 5's devices (what
#           net_g2_cpp calls);
#   g2_vt   the same with all three devices off: relaxation bounds
#           only, the method SAS documents for statistics like G^2;
#   fisher  the same code in Fisher mode, for the cost of G^2 against
#           Fisher's test by identical code;
#   v5      .rxc_net_bound2_cpp(x), version 5 for Fisher's test;
#   fexact  R's FEXACT through .Call, at the smallest workspace from
#           2e5 that succeeds.
#
# Tables: the 51 profiling tables (including the six classical
# problems), the 200 grid tables and the 12 wide tables of
# v5x_tables.R.
#
# usage (from the repository root):
#   FISHER_O2_LIB=<lib> BENCH_OUT_DIR=analysis/data/derived_data/g2_prototype \
#     Rscript analysis/scripts/g2_prototype/time_g2_pkg.R [budget_s]
# Output: time_g2_pkg.csv, time_g2_pkg_drops.csv, time_g2_pkg_session.txt

args <- commandArgs(TRUE)
budget <- if (length(args)) as.numeric(args[1]) else 30
source('analysis/scripts/rx2_bench_protocol.R')
ns <- asNamespace('fisherexacttestrx2')
g2_kern <- get('.rxc_net_g2_cpp', ns)
v5_kern <- get('.rxc_net_bound2_cpp', ns)

here <- 'analysis/scripts/rxc_net_bound_profile'
source(file.path(here, 'v5x_tables.R'))
tabs <- c(prof, grid, wide)
set_of <- rep(c('prof', 'grid', 'wide'),
  c(length(prof), length(grid), length(wide)))
if (bench_smoke) {
  keep <- c(1:3, length(prof) + 1:3)
  tabs <- tabs[keep]
  set_of <- set_of[keep]
}

make_fs <- function(x, ws) {
  force(x)
  force(ws)
  list(
    g2 = function() g2_kern(x),
    g2_vt = function() g2_kern(x, 'g2', FALSE, FALSE, FALSE),
    fisher = function() g2_kern(x, 'fisher'),
    v5 = function() v5_kern(x),
    fexact = function() .Call(C_Fexact, x, c(-1, 100, 0), ws, 30L))
}

write_session('time_g2_pkg_session.txt')
rows <- list()
drops <- list()
for (i in seq_along(tabs)) {
  x <- tabs[[i]]
  storage.mode(x) <- 'integer'
  nm <- names(tabs)[i]
  fw <- fexact_ws(x)
  if (is.na(fw$p)) {
    drops[[length(drops) + 1]] <- data.frame(table = nm,
      reason = 'FEXACT failed at every workspace')
    next
  }
  fs <- make_fs(x, fw$ws)
  slow_ok <- probe_ok(fs$g2_vt, budget) && probe_ok(fs$fexact, budget)
  if (!slow_ok) {
    drops[[length(drops) + 1]] <- data.frame(table = nm,
      reason = sprintf('over %g s budget', budget))
    next
  }
  p_g2 <- fs$g2()
  p_vt <- fs$g2_vt()
  p_fi <- fs$fisher()
  p_v5 <- fs$v5()
  stopifnot(abs(p_vt - p_g2) <= 1e-10 * p_g2,
    abs(p_fi - fw$p) <= 1e-9 * fw$p + 1e-15,
    abs(p_v5 - fw$p) <= 1e-9 * fw$p + 1e-15)
  t1 <- system.time(fs$g2_vt())[['elapsed']]
  reps <- if (t1 < 0.002) 201L else if (t1 < 0.05) 31L else 11L
  med <- bench_set(fs, reps)
  rows[[length(rows) + 1]] <- data.frame(set = set_of[i], table = nm,
    m = nrow(x), k = ncol(x), n = sum(x), ws = fw$ws, reps = reps,
    p_g2 = p_g2, p_fisher = fw$p, t(med))
  if (i %% 25 == 0) cat(i, 'of', length(tabs), '\n')
}
res <- do.call(rbind, rows)
write.csv(res, file.path(out_dir, 'time_g2_pkg.csv'), row.names = FALSE)
if (length(drops)) {
  write.csv(do.call(rbind, drops), file.path(out_dir,
    'time_g2_pkg_drops.csv'), row.names = FALSE)
}
stopCluster(timer)

q <- function(v) round(quantile(v, c(0.25, 0.5, 0.75)), 2)
cat('tables timed:', nrow(res), ' dropped:', length(drops), '\n')
cat('g2_vt / g2 (gain from version 5 devices):', q(res$g2_vt / res$g2),
  ' g2 faster on', sum(res$g2 < res$g2_vt), '\n')
cat('g2 / fisher, same code:', q(res$g2 / res$fisher), '\n')
cat('g2 / v5 (G^2 against version 5 for Fisher):', q(res$g2 / res$v5), '\n')
cat('g2 / fexact (G^2 against FEXACT for Fisher):', q(res$g2 / res$fexact),
  '\n')
cl <- res[grepl('^mp_', res$table), ]
print(cbind(cl[, c('table', 'm', 'k', 'n')],
  signif(cl[, c('g2', 'g2_vt', 'fisher', 'v5', 'fexact')] * 1e3, 3)),
  row.names = FALSE)

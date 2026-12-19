# benchmark_rxc_tree_dp_fexact.R
#
# The second-generation m x c tree kernel (.rxc_tree_dp_cpp,
# tree-rxc-dp) against raw FEXACT, the .Call that
# stats::fisher.test issues, with R-level wrapper overhead stripped
# from both sides. Same protocol and the same table sets as
# benchmark_rxc_fexact.R, so the two outputs can be read side by
# side; this script does not time the frozen kernel or the network
# routine, and it does not touch rxc_fexact_benchmark.csv.
#
# Table sets (definitions copied verbatim from
# benchmark_rxc_fexact.R and benchmark_rxc_tree_dp.R):
#   grid   seeded random grid, equal row margins (seed 20260411)
#   mp     the six problems of Table 1 of Mehta and Patel (1983)
#   sk     twelve selected tables with variable row margins
#   ugrid  seeded grid with unequal row margins (seed 20261119)
#   fixed  the eight random tables of the improvement plan
#          (seed 20261122)
# A routine is feasible on a table when one solve completes inside
# the budget (120 s for mp, 20 s otherwise).
#
# Also writes the small-p check of the new kernel against log-space
# brute-force enumeration (diag(k, 3), as in verify_rxc.R).
#
# Timing runs must use an optimized install made from a copy without
# object files (see benchmark_rxc_tree_dp.R for why):
#   FISHER_O2_LIB=<lib> Rscript analysis/scripts/benchmark_rxc_tree_dp_fexact.R
#
# Output: analysis/data/derived_data/rxc_tree_dp_fexact.csv
#         analysis/data/derived_data/rxc_tree_dp_small_p.csv
#         analysis/data/derived_data/rxc_tree_dp_fexact_session.txt

o2_lib <- Sys.getenv('FISHER_O2_LIB')
if (!nzchar(o2_lib)) {
  stop('Set FISHER_O2_LIB to an R CMD INSTALL library; ',
       'load_all() builds are not valid for timing.')
}
library(fisherexacttestrx2, lib.loc = o2_lib)
ns <- asNamespace('fisherexacttestrx2')
k_dp <- get('.rxc_tree_dp_cpp', ns)
suppressMessages({
  library(microbenchmark)
  library(parallel)
})
out_dir <- 'analysis/data/derived_data'

C_Fexact <- stats:::C_Fexact
fexact_raw <- function(xi, ws = 2e5) {
  .Call(C_Fexact, xi, c(-1, 100, 0), ws, 30L)
}
# FEXACT at the smallest workspace that succeeds, trying R's default
# (fisher.test(workspace = 200000)) first: FEXACT sets up its whole
# workspace on every call, so a larger one slows small tables.
fexact_ws <- function(xi) {
  for (ws in c(2e5, 2e6, 2e7, 2e8)) {
    ok <- tryCatch({ fexact_raw(xi, ws); TRUE }, error = function(e) FALSE)
    if (ok) return(ws)
  }
  NA_real_
}

# Replicate rule of benchmark_rxc_fexact.R: 15 replicates when one
# solve takes under 0.05 s, 5 under 1 s, otherwise the single
# budgeted solve itself.
# All timing runs in one worker process (a PSOCK node) that never
# forks. The budgeted trial solves below fork this process, and FEXACT
# timed here just after a fork measured about 18 microseconds on small
# tables against about 4.5 without one (2026-11-24,
# docs/rxc_tree_dp_speedup_study_2026-11-24.md, Section 3); the
# kernels were not affected. Runs made before that date timed FEXACT
# in this process, after the fork.
timer <- makePSOCKcluster(1)
invisible(clusterCall(timer, function(lib) {
  suppressMessages(library(fisherexacttestrx2, lib.loc = lib))
  NULL
}, o2_lib))
# routine: 'fexact' or the name of a kernel in the package namespace.
bench_q <- function(routine, x, ws, reps) {
  clusterCall(timer, function(routine, x, ws, reps) {
    # FEXACT goes through one R function, as each kernel goes through
    # its generated wrapper, so both sides carry the same call layers.
    f <- if (routine == 'fexact') {
      cf <- stats:::C_Fexact
      fexact_raw <- function(xi, ws) .Call(cf, xi, c(-1, 100, 0), ws, 30L)
      function() fexact_raw(x, ws)
    } else {
      k <- get(routine, asNamespace('fisherexacttestrx2'))
      function() k(x)
    }
    tm <- microbenchmark::microbenchmark(f(), times = reps, unit = 's')
    stats::quantile(tm$time, c(0.25, 0.5, 0.75), names = FALSE) / 1e9
  }, routine, x, ws, reps)[[1]]
}
reps_for <- function(secs) if (secs < 0.05) 15L else 5L
with_budget <- function(f, budget_s) {
  job <- mcparallel({
    t0 <- proc.time()[['elapsed']]
    val <- f()
    list(p = val, secs = proc.time()[['elapsed']] - t0)
  })
  res <- mccollect(job, wait = FALSE, timeout = budget_s)
  if (is.null(res)) {
    tools::pskill(job$pid)
    tools::pskill(job$pid, tools::SIGKILL)
    suppressWarnings(try(mccollect(job), silent = TRUE))
    return(NULL)
  }
  val <- res[[1]]
  if (inherits(val, 'try-error')) return(NULL)
  val
}
time_routine <- function(routine, x, solve) {
  if (is.null(solve)) return(rep(NA_real_, 3))
  if (solve$secs >= 1) return(rep(solve$secs, 3))
  bench_q(routine, x, NA, reps_for(solve$secs))
}

# The kernel's orientation rule (canonical_order in
# src/rxc_tree_dp.cpp), restated so the output records whether each
# table was transposed.
orient_cost <- function(cols, m) {
  cs <- sort(cols)
  if (length(cs) <= 2) return(0)
  cs <- cs[seq_len(length(cs) - 2)]
  sum(lgamma(cs + m) - lgamma(cs + 1) - lgamma(m))
}
transposed <- function(d) {
  orient_cost(rowSums(d), ncol(d)) < orient_cost(colSums(d), nrow(d))
}

time_one <- function(dat, label, set, budget_s) {
  xi <- dat
  storage.mode(xi) <- 'integer'
  ws <- fexact_ws(xi)
  p_fx <- if (is.na(ws)) NA_real_ else fexact_raw(xi, ws)
  s_dp <- with_budget(function() k_dp(xi), budget_s)
  t_fx <- if (is.na(ws)) rep(NA_real_, 3) else
    bench_q('fexact', xi, ws, 15L)
  t_dp <- time_routine('.rxc_tree_dp_cpp', xi, s_dp)
  data.frame(
    label = label, set = set, m = nrow(dat), c = ncol(dat),
    n = sum(dat), transposed = transposed(dat), p_fexact = p_fx,
    ws_fexact = ws,
    dp_feasible = !is.null(s_dp),
    p_dp = if (is.null(s_dp)) NA_real_ else s_dp$p,
    rel_dev = if (is.null(s_dp)) NA_real_ else (s_dp$p - p_fx) / p_fx,
    t_fexact_us = 1e6 * t_fx[2], t_dp_us = 1e6 * t_dp[2],
    t_fexact_q1_us = 1e6 * t_fx[1], t_fexact_q3_us = 1e6 * t_fx[3],
    t_dp_q1_us = 1e6 * t_dp[1], t_dp_q3_us = 1e6 * t_dp[3],
    ratio = t_fx[2] / t_dp[2])
}

rand_rxc <- function(m, c, rho) {
  y <- matrix(0L, m, c)
  for (i in 1:m) {
    draw <- sample.int(c, rho, replace = TRUE)
    for (j in 1:c) y[i, j] <- sum(draw == j)
  }
  y
}

# Set grid: as set 1 of benchmark_rxc_fexact.R.
set.seed(20260411)
cells <- expand.grid(m = 3:5, c = 3:4, rho = c(2, 4, 6, 8))
grid_tabs <- list()
for (k in seq_len(nrow(cells))) {
  for (rep in 1:6) {
    dat <- rand_rxc(cells$m[k], cells$c[k], cells$rho[k])
    if (any(colSums(dat) == 0) || any(rowSums(dat) == 0)) next
    grid_tabs[[length(grid_tabs) + 1L]] <- list(
      dat = dat,
      label = sprintf('grid_m%d_c%d_rho%d', cells$m[k], cells$c[k],
                      cells$rho[k]))
  }
}

# Set ugrid: as set 4 of benchmark_rxc_fexact.R.
set.seed(20261119)
ucells <- expand.grid(m = 3:5, c = 3:4)
ugrid_tabs <- list()
for (k in seq_len(nrow(ucells))) {
  for (rep in 1:6) {
    mm <- ucells$m[k]
    cc <- ucells$c[k]
    rho_i <- sample(2:10, mm, replace = TRUE)
    dat <- matrix(0L, mm, cc)
    for (i in 1:mm) {
      draw <- sample.int(cc, rho_i[i], replace = TRUE)
      for (j in 1:cc) dat[i, j] <- sum(draw == j)
    }
    if (any(colSums(dat) == 0)) next
    ugrid_tabs[[length(ugrid_tabs) + 1L]] <- list(
      dat = dat, label = sprintf('ugrid_m%d_c%d', mm, cc))
  }
}

# Set fixed: as benchmark_rxc_tree_dp.R.
rand_margins <- function(m, c, n) {
  r <- as.integer(rmultinom(1, n, rep(1, m)))
  cc <- as.integer(rmultinom(1, n, rep(1, c)))
  r2dtable(1, r, cc)[[1]]
}
set.seed(20261122)
fixed <- list(
  r4x4n40 = rand_margins(4, 4, 40), r4x4n60 = rand_margins(4, 4, 60),
  r3x5n50 = rand_margins(3, 5, 50), r5x3n50 = rand_margins(5, 3, 50),
  r4x5n36 = rand_margins(4, 5, 36), r5x4n36 = rand_margins(5, 4, 36),
  r3x4n90 = rand_margins(3, 4, 90), r3x3n150 = rand_margins(3, 3, 150))

mp <- list(
  mp1 = matrix(c(1,1,1,0,0,0,1,3,3, 4,4,4,4,4,4,4,1,1),
               nrow = 2, byrow = TRUE),
  mp2 = matrix(c(2,0,1,2,6, 1,3,1,1,1, 1,0,3,1,0, 1,2,1,2,0),
               nrow = 4, byrow = TRUE),
  mp3 = matrix(c(2,0,1,2,6,5, 1,3,1,1,1,2, 1,0,3,1,0,0,
                 1,2,1,2,0,0), nrow = 4, byrow = TRUE),
  mp4 = matrix(c(1,1,1,0,0,0,1,2,4, 4,4,4,5,5,5,6,5,0,
                 1,1,1,0,0,0,1,2,4), nrow = 3, byrow = TRUE),
  mp5 = matrix(c(1,2,2,1,1,0, 2,0,0,2,3,0, 0,1,1,1,2,7,
                 1,1,2,0,0,0, 0,1,1,1,1,0), nrow = 5, byrow = TRUE),
  mp6 = matrix(c(1,2,2,1,1,0,1, 2,0,0,2,3,0,0, 0,1,1,1,2,7,3,
                 1,1,2,0,0,0,1, 0,1,1,1,1,0,0),
               nrow = 5, byrow = TRUE)
)

sk <- list(
  sk1 = matrix(c(4,3,6,8,3, 0,0,2,0,0, 1,0,1,0,0),
               nrow = 3, byrow = TRUE),
  sk2 = matrix(c(1,5,5,5,5,3, 0,0,1,0,0,1, 0,0,1,0,1,0),
               nrow = 3, byrow = TRUE),
  sk3 = matrix(c(4,5,3,7,4,3,4, 0,0,0,0,1,1,0, 0,0,1,0,0,0,1),
               nrow = 3, byrow = TRUE),
  sk4 = matrix(c(6,4,8,5,8,5, 3,0,1,1,0,1, 1,0,0,0,0,1),
               nrow = 3, byrow = TRUE),
  sk5 = matrix(c(9,12,8,5,4,5,5, 1,0,0,0,0,1,0, 0,0,1,0,0,1,0),
               nrow = 3, byrow = TRUE),
  sk6 = matrix(c(18,20,21,14,17, 1,1,0,1,1, 0,1,0,1,1),
               nrow = 3, byrow = TRUE),
  sk7 = matrix(c(2,2,1,4,3, 1,1,1,2,3, 0,2,1,1,0, 0,0,0,0,2),
               nrow = 4, byrow = TRUE),
  sk8 = matrix(c(2,3,5,3,3, 0,1,5,2,0, 1,1,1,1,0, 0,1,0,1,0),
               nrow = 4, byrow = TRUE),
  sk9 = matrix(c(2,1,3,3,4,3, 1,2,0,1,2,2, 0,1,1,0,2,0,
                 1,0,0,0,0,1), nrow = 4, byrow = TRUE),
  sk10 = matrix(c(3,1,5,4,2,3, 0,2,0,4,1,3, 0,1,0,1,0,2,
                  0,1,1,1,1,0), nrow = 4, byrow = TRUE),
  sk11 = matrix(c(3,1,2,2,1,2,1, 4,1,1,0,0,2,0, 2,0,1,1,0,0,0,
                  0,0,0,1,0,1,0), nrow = 4, byrow = TRUE),
  sk12 = matrix(c(2,3,1,5,5,4, 2,1,1,2,1,5, 0,1,0,2,2,1,
                  0,0,1,2,1,0, 0,0,0,2,0,0), nrow = 5, byrow = TRUE)
)

rows <- list()
add <- function(dat, label, set, budget) {
  rows[[length(rows) + 1L]] <<- time_one(dat, label, set, budget)
}
for (g in grid_tabs) add(g$dat, g$label, 'grid', 20)
for (nm in names(mp)) add(mp[[nm]], nm, 'mp', 120)
for (nm in names(sk)) add(sk[[nm]], nm, 'sk', 20)
for (g in ugrid_tabs) add(g$dat, g$label, 'ugrid', 20)
for (nm in names(fixed)) add(fixed[[nm]], nm, 'fixed', 20)
res <- do.call(rbind, rows)

commit <- tryCatch(system2('git', c('rev-parse', '--short', 'HEAD'),
                           stdout = TRUE), error = function(e) NA)
dirty <- length(tryCatch(system2('git', c('status', '--porcelain', 'src'),
                                 stdout = TRUE), error = function(e) 1)) > 0
res$commit <- paste0(commit, if (dirty) '-dirty' else '')
res$date <- format(Sys.time(), '%Y-%m-%d %H:%M %Z')
write.csv(res, file.path(out_dir, 'rxc_tree_dp_fexact.csv'),
          row.names = FALSE)

# Small-p check against log-space brute force (verify_rxc.R).
brute_3x3 <- function(y, tol = 3.45254e-7) {
  r <- rowSums(y); cc <- colSums(y); n <- sum(y)
  g <- expand.grid(a = 0:r[1], b = 0:r[1], d = 0:r[2], e = 0:r[2])
  g <- g[g$a + g$b <= r[1] & g$d + g$e <= r[2], ]
  z13 <- r[1] - g$a - g$b
  z23 <- r[2] - g$d - g$e
  z31 <- cc[1] - g$a - g$d
  z32 <- cc[2] - g$b - g$e
  z33 <- cc[3] - z13 - z23
  ok <- z31 >= 0 & z32 >= 0 & z33 >= 0
  z <- cbind(as.matrix(g[ok, ]), z13[ok], z23[ok], z31[ok], z32[ok],
             z33[ok])
  k <- sum(lfactorial(r)) + sum(lfactorial(cc)) - lfactorial(n)
  lp <- k - rowSums(lfactorial(z))
  lobs <- k - sum(lfactorial(y))
  ls <- sort(lp[!(exp(lp) - exp(lobs) > exp(lobs) * tol)])
  mx <- max(ls)
  exp(mx) * sum(exp(ls - mx))
}
small_p <- do.call(rbind, lapply(c(4, 8, 12, 16, 20, 25), function(k) {
  y <- diag(k, 3)
  storage.mode(y) <- 'integer'
  ref <- brute_3x3(y)
  data.frame(table = sprintf('diag(%d, 3)', k), p_brute = ref,
             rel_dp = abs(k_dp(y) / ref - 1))
}))
write.csv(small_p, file.path(out_dir, 'rxc_tree_dp_small_p.csv'),
          row.names = FALSE)

writeLines(c(sprintf('run: %s', res$date[1]),
             sprintf('commit: %s', res$commit[1]),
             sprintf('cpu: %s', tryCatch(
               system('sysctl -n machdep.cpu.brand_string',
                      intern = TRUE), error = function(e) 'unknown')),
             capture.output(sessionInfo())),
           file.path(out_dir, 'rxc_tree_dp_fexact_session.txt'))

stopCluster(timer)
stopifnot(max(abs(res$rel_dev), na.rm = TRUE) < 1e-9,
          max(small_p$rel_dp) < 1e-10)
print(res[res$set %in% c('mp', 'fixed'),
          c('label', 'm', 'c', 'transposed', 'dp_feasible',
            't_fexact_us', 't_dp_us', 'ratio', 'rel_dev')],
      digits = 3, row.names = FALSE)
for (s in c('grid', 'sk', 'ugrid')) {
  x <- res[res$set == s & res$dp_feasible, ]
  cat(sprintf('%s: %d tables, median ratio %.2f, ahead on %d, summed %.3f\n',
              s, nrow(x), stats::median(x$ratio), sum(x$ratio > 1),
              sum(x$t_fexact_us) / sum(x$t_dp_us)))
}
print(small_p, digits = 3)

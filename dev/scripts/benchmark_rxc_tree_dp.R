## benchmark_rxc_tree_dp.R
##
## Times the second-generation m x c tree kernel (.rxc_tree_dp_cpp,
## tree-rxc-dp) against the frozen first-generation kernel
## (.rxc_tree_memo_cpp, tree-rxc) on the fixed table set of
## docs/rxc_tree_improvement_plan_2026-11-22.md, Section 2, and checks
## that the two agree. Each step of the plan reruns this script.
##
## load_all() compiles with -O0 and is not valid for timing. Install
## an optimized build first, from a copy WITHOUT object files:
## `R CMD INSTALL .` reuses any src/*.o newer than its source, and
## load_all() leaves -O0 objects there, so installing in place can
## silently link unoptimized code (observed 2026-11-22). From the
## repository root:
##   rsync -a --exclude '*.o' --exclude '*.so' --exclude .git \
##     --exclude analysis --exclude docs --exclude archive ./ <copy>/
##   R CMD INSTALL --library=<lib> <copy>
##   FISHER_O2_LIB=<lib> Rscript analysis/scripts/benchmark_rxc_tree_dp.R
## The install log should show one clang++ line per source file.
##
## Set RXC_SKIP_SLOW=1 to skip problems 4 and 5 (about 90 s together
## on the frozen kernel).
##
## Output: analysis/data/derived_data/rxc_tree_dp_benchmark.csv,
## one row per table, with the compiler flags and the git commit.

o2_lib <- Sys.getenv('FISHER_O2_LIB')
if (!nzchar(o2_lib)) {
  stop('Set FISHER_O2_LIB to an R CMD INSTALL library; ',
       'load_all() builds are not valid for timing.')
}
library(fisherexacttestrx2, lib.loc = o2_lib)
ns <- asNamespace('fisherexacttestrx2')
k_memo <- get('.rxc_tree_memo_cpp', ns)
k_dp <- get('.rxc_tree_dp_cpp', ns)

as_int <- function(x) {
  storage.mode(x) <- 'integer'
  x
}

mp <- list(
  mp1 = matrix(c(1, 1, 1, 0, 0, 0, 1, 3, 3, 4, 4, 4, 4, 4, 4, 4, 1, 1),
               nrow = 2, byrow = TRUE),
  mp2 = matrix(c(2, 0, 1, 2, 6, 1, 3, 1, 1, 1, 1, 0, 3, 1, 0,
                 1, 2, 1, 2, 0), nrow = 4, byrow = TRUE),
  mp3 = matrix(c(2, 0, 1, 2, 6, 5, 1, 3, 1, 1, 1, 2, 1, 0, 3, 1, 0, 0,
                 1, 2, 1, 2, 0, 0), nrow = 4, byrow = TRUE),
  mp4 = matrix(c(1, 1, 1, 0, 0, 0, 1, 2, 4, 4, 4, 4, 5, 5, 5, 6, 5, 0,
                 1, 1, 1, 0, 0, 0, 1, 2, 4), nrow = 3, byrow = TRUE),
  mp5 = matrix(c(1, 2, 2, 1, 1, 0, 2, 0, 0, 2, 3, 0, 0, 1, 1, 1, 2, 7,
                 1, 1, 2, 0, 0, 0, 0, 1, 1, 1, 1, 0), nrow = 5,
               byrow = TRUE)
)
rand_rxc <- function(m, c, n) {
  r <- as.integer(rmultinom(1, n, rep(1, m)))
  cc <- as.integer(rmultinom(1, n, rep(1, c)))
  r2dtable(1, r, cc)[[1]]
}
set.seed(20261122)
rnd <- list(
  r4x4n40 = rand_rxc(4, 4, 40), r4x4n60 = rand_rxc(4, 4, 60),
  r3x5n50 = rand_rxc(3, 5, 50), r5x3n50 = rand_rxc(5, 3, 50),
  r4x5n36 = rand_rxc(4, 5, 36), r5x4n36 = rand_rxc(5, 4, 36),
  r3x4n90 = rand_rxc(3, 4, 90), r3x3n150 = rand_rxc(3, 3, 150))
tabs <- lapply(c(mp, rnd), as_int)
if (nzchar(Sys.getenv('RXC_SKIP_SLOW'))) tabs[c('mp4', 'mp5')] <- NULL

## Minimum over repeats; tiny tables are timed in a loop.
time_min <- function(f, d) {
  t1 <- system.time(p <- f(d))[['elapsed']]
  if (t1 > 2) return(c(t1, p))
  if (t1 > 0.05) {
    return(c(min(t1, replicate(3, system.time(f(d))[['elapsed']])), p))
  }
  k <- 1L
  repeat {
    t <- system.time(for (i in seq_len(k)) f(d))[['elapsed']]
    if (t > 0.2) break
    k <- k * 4L
  }
  best <- min(t, replicate(2, system.time(for (i in seq_len(k)) f(d))[['elapsed']]))
  c(best / k, p)
}

flags <- tryCatch(system2(file.path(R.home('bin'), 'R'),
                          c('CMD', 'config', 'CXXFLAGS'), stdout = TRUE),
                  error = function(e) NA_character_)
commit <- tryCatch(system2('git', c('rev-parse', '--short', 'HEAD'),
                           stdout = TRUE), error = function(e) NA_character_)
dirty <- length(tryCatch(system2('git', c('status', '--porcelain', 'src'),
                                 stdout = TRUE), error = function(e) 1)) > 0

rows <- lapply(names(tabs), function(nm) {
  d <- tabs[[nm]]
  a <- time_min(k_memo, d)
  b <- time_min(k_dp, d)
  # The kernels add the same masses in a different order. The frozen
  # kernel adds every table of S one at a time (up to 1e8 terms on
  # problems 4 and 5) and drifts by about 2e-10 relative; the new one
  # adds subtree masses in closed form. A misclassified subtree would
  # differ by at least one table probability, far above this gate.
  stopifnot(abs(a[2] - b[2]) <= 1e-9 * a[2])
  f <- fisher.test(d, workspace = 2e8)$p.value
  data.frame(table = nm, m = nrow(d), c = ncol(d), n = sum(d),
             p = a[2], memo_ms = 1e3 * a[1], dp_ms = 1e3 * b[1],
             speedup = a[1] / b[1], rel_diff = abs(a[2] - b[2]) / a[2],
             memo_vs_fisher = (a[2] - f) / f, dp_vs_fisher = (b[2] - f) / f)
})
res <- do.call(rbind, rows)
res$cxxflags <- paste(flags, collapse = ' ')
res$commit <- paste0(commit, if (dirty) '-dirty' else '')
res$date <- format(Sys.time(), '%Y-%m-%d %H:%M %Z')

out <- 'analysis/data/derived_data/rxc_tree_dp_benchmark.csv'
write.csv(res, out, row.names = FALSE)
print(format(res[, c('table', 'm', 'c', 'n', 'memo_ms', 'dp_ms', 'speedup',
                     'rel_diff', 'memo_vs_fisher', 'dp_vs_fisher')],
             digits = 3), row.names = FALSE)
cat('\nflags:', res$cxxflags[1], ' commit:', res$commit[1], '\n')
cat('wrote', out, '\n')

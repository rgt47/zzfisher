# Screening timings for the G² prototype (rxc_net_g2.cpp).
#
# Not paper-grade: the prototype is built by sourceCpp at -O2 and
# timed in this process (no fork before timing, one interleaved
# microbenchmark call per table after a warm-up). The paper-grade
# protocol (rx2_bench_protocol.R) needs the kernel in the package.
#
# Per table, three routines:
#   g2_v5  G² with exact two-column bounds, the two-column finish and
#          group settling (version 5's devices);
#   g2_vt  G² with all three off: relaxation bounds only, the method
#          SAS PROC FREQ documents for non-linear statistics;
#   fisher Fisher's test by the same code, for the cost of G²
#          relative to Fisher.
# A routine is timed only if an untimed run in a forked child finishes
# within the budget; otherwise its time is recorded as NA, over.
#
# Tables: the 51 profiling tables (incl. the classical problems) and
# the 200 grid tables of the version 5 speedup study (v5x_tables.R).
#
# usage (from the repository root):
#   Rscript analysis/scripts/g2_prototype/time_g2.R [budget_s]
# Output: analysis/data/derived_data/g2_prototype/time_g2.csv

args <- commandArgs(TRUE)
budget <- if (length(args)) as.numeric(args[1]) else 30
proto <- 'analysis/scripts/g2_prototype'
here <- 'analysis/scripts/rxc_net_bound_profile'
out_dir <- 'analysis/data/derived_data/g2_prototype'
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
suppressMessages({
  library(microbenchmark)
  library(parallel)
})
Sys.setenv(PKG_CXXFLAGS = '-O2')
Rcpp::sourceCpp(file.path(proto, 'rxc_net_g2.cpp'),
  cacheDir = file.path(tempdir(), 'g2build'))
source(file.path(here, 'v5x_tables.R'))
tabs <- c(prof, grid)
set_of <- rep(c('prof', 'grid'), c(length(prof), length(grid)))

probe <- function(f) {
  job <- mcparallel(f())
  res <- mccollect(job, wait = FALSE, timeout = budget)
  if (is.null(res)) {
    tools::pskill(job$pid, tools::SIGKILL)
    suppressWarnings(try(mccollect(job), silent = TRUE))
    return(NA_real_)
  }
  res[[1]]
}

make_fs <- function(x) {
  force(x)
  list(
    g2_v5 = function() .rxc_net_g2_cpp(x, 'g2'),
    g2_vt = function() .rxc_net_g2_cpp(x, 'g2', FALSE, FALSE, FALSE),
    fisher = function() .rxc_net_g2_cpp(x, 'fisher'))
}

time_set <- function(fs, reps) {
  t0 <- proc.time()[['elapsed']]
  repeat {
    for (f in fs) f()
    if (proc.time()[['elapsed']] - t0 > 0.02) break
  }
  for (nm in names(fs)) assign(nm, fs[[nm]])
  exprs <- lapply(names(fs), function(nm) call(nm))
  names(exprs) <- names(fs)
  tm <- microbenchmark(list = exprs, times = reps, unit = 's',
    control = list(order = 'random'))
  tapply(tm$time, tm$expr, median)[names(fs)] / 1e9
}

rows <- list()
for (t in seq_along(tabs)) {
  x <- tabs[[t]]
  storage.mode(x) <- 'integer'
  fs <- make_fs(x)
  p <- vapply(fs, probe, numeric(1))
  ok <- !is.na(p)
  if (ok[['g2_v5']] && ok[['g2_vt']])
    stopifnot(abs(p[['g2_v5']] - p[['g2_vt']]) <=
      1e-10 * max(p[['g2_v5']], 1e-300))
  if (ok[['fisher']]) {
    pf <- fisher.test(x, workspace = 2e8)$p.value
    stopifnot(abs(p[['fisher']] - pf) <= 1e-9 * pf)
  }
  tm <- rep(NA_real_, 3)
  names(tm) <- names(fs)
  if (any(ok)) {
    slow <- max(vapply(fs[ok], function(f) system.time(f())[['elapsed']],
      numeric(1)))
    reps <- if (slow > 1) 3L else if (slow > 0.05) 11L else 51L
    tm[ok] <- time_set(fs[ok], reps)
  }
  cnt <- function(on) {
    if (!ok[[if (on) 'g2_v5' else 'g2_vt']]) return(c(NA, NA))
    s <- if (on) .rxc_net_g2_cpp(x, 'g2', stats = TRUE) else
      .rxc_net_g2_cpp(x, 'g2', FALSE, FALSE, FALSE, TRUE)
    if (is.null(s$layers)) return(c(0, 0))
    c(sum(s$layers$built), sum(s$layers$classes))
  }
  cf <- if (ok[['fisher']]) {
    s <- .rxc_net_g2_cpp(x, 'fisher', stats = TRUE)
    if (is.null(s$layers)) 0 else sum(s$layers$classes)
  } else NA
  c5 <- cnt(TRUE)
  rows[[t]] <- data.frame(set = set_of[t], table = names(tabs)[t],
    m = nrow(x), k = ncol(x), n = sum(x), p_g2 = p[['g2_v5']],
    t_g2_v5 = tm[['g2_v5']], t_g2_vt = tm[['g2_vt']],
    t_fisher = tm[['fisher']], states_v5 = c5[1], classes_v5 = c5[2],
    classes_fisher = cf)
  if (t %% 25 == 0) cat(t, 'of', length(tabs), '\n')
}
res <- do.call(rbind, rows)
write.csv(res, file.path(out_dir, 'time_g2.csv'), row.names = FALSE)
writeLines(c(paste('date:', format(Sys.time(), '%Y-%m-%d %H:%M %Z')),
  paste('R:', R.version.string), paste('platform:', R.version$platform),
  paste('budget_s:', budget)), file.path(out_dir, 'time_g2_session.txt'))

ok <- !is.na(res$t_g2_v5) & !is.na(res$t_g2_vt)
r_vt <- res$t_g2_vt[ok] / res$t_g2_v5[ok]
cat('tables:', nrow(res), ' both G2 routines timed:', sum(ok), '\n')
cat('g2_vt over budget:', sum(is.na(res$t_g2_vt)),
  ' g2_v5 over budget:', sum(is.na(res$t_g2_v5)), '\n')
cat('vt time / v5 time: median', signif(median(r_vt), 3),
  ' quartiles', signif(quantile(r_vt, c(0.25, 0.75)), 3),
  ' v5 faster on', sum(r_vt > 1), '\n')
okf <- !is.na(res$t_g2_v5) & !is.na(res$t_fisher)
cat('g2_v5 time / fisher time: median',
  signif(median(res$t_g2_v5[okf] / res$t_fisher[okf]), 3), '\n')
cat('classes g2 / fisher: median',
  signif(median(res$classes_v5[okf] / pmax(res$classes_fisher[okf], 1)),
    3), '\n')
print(res[res$set == 'prof' & grepl('^mp', res$table),
  c('table', 'm', 'k', 'n', 'p_g2', 't_g2_v5', 't_g2_vt', 't_fisher')])

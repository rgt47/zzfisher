## The readable network kernels on the six problems of Table 1 of
## Mehta and Patel (1983), against raw FEXACT (the .Call that
## stats::fisher.test issues, R-level overhead stripped) and the
## merging kernel of paper 02. Protocol as in benchmark_rxc_fexact.R:
## one budgeted solve per routine in a forked child (120 s), then 15
## replicates when a solve takes under 0.05 s, 5 under 1 s, and
## otherwise the single budgeted solve.
##
## Usage:
##   FISHER_O2_LIB=<lib> Rscript analysis/scripts/benchmark_rxc_net_classical.R
## Output: analysis/data/derived_data/rxc_net_classical.csv

o2_lib <- Sys.getenv('FISHER_O2_LIB')
stopifnot(nzchar(o2_lib))
library(fisherexacttestrx2, lib.loc = o2_lib)
ns <- asNamespace('fisherexacttestrx2')
suppressMessages({
  library(microbenchmark)
  library(parallel)
})
routines <- list(
  v1 = get('.rxc_net_simple_cpp', ns),
  v3 = get('.rxc_net_fast_cpp', ns),
  v4 = get('.rxc_net_bound_cpp', ns),
  v4_exact = function(d) get('.rxc_net_bound_cpp', ns)(d, TRUE),
  sweep = get('.rxc_net_sweep_cpp', ns))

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
bench_med <- function(f, reps) {
  median(microbenchmark(f(), times = reps, unit = 's')$time) / 1e9
}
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
time_routine <- function(f, budget_s = 120) {
  s <- with_budget(f, budget_s)
  if (is.null(s)) return(c(p = NA, secs = NA))
  secs <- if (s$secs >= 1) s$secs else
    bench_med(f, if (s$secs < 0.05) 15L else 5L)
  c(p = s$p, secs = secs)
}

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
               nrow = 5, byrow = TRUE))
mp_ref <- c(.0680, .0911, .0454, .0354, .0258, .0393)

rows <- list()
for (k in seq_along(mp)) {
  dat <- mp[[k]]
  storage.mode(dat) <- 'integer'
  ws <- fexact_ws(dat)
  p_fx <- fexact_raw(dat, ws)
  t_fx <- bench_med(function() fexact_raw(dat, ws), 15L)
  rec <- data.frame(problem = names(mp)[k], m = nrow(dat), c = ncol(dat),
    n = sum(dat), p_published = mp_ref[k], p_fexact = p_fx,
    ws_fexact = ws,
    us_fexact = 1e6 * t_fx)
  for (nm in names(routines)) {
    f <- routines[[nm]]
    tr <- time_routine(function() f(dat))
    rec[[paste0('us_', nm)]] <- 1e6 * tr[['secs']]
    rec[[paste0('dev_', nm)]] <- abs(tr[['p']] - p_fx)
  }
  rows[[k]] <- rec
  cat(sprintf('%s done\n', names(mp)[k]))
}
res <- do.call(rbind, rows)
write.csv(res, file.path('analysis', 'data', 'derived_data',
  'rxc_net_classical.csv'), row.names = FALSE)

cat('\nTime in microseconds (NA: no solve within 120 s):\n')
print(res[, c('problem', 'm', 'c', 'n', 'us_fexact', 'us_v1', 'us_v3',
  'us_v4', 'us_v4_exact', 'us_sweep')], row.names = FALSE, digits = 4)
cat('\nRatio to raw FEXACT (below 1 is faster):\n')
rt <- data.frame(problem = res$problem,
  v1 = res$us_v1 / res$us_fexact, v3 = res$us_v3 / res$us_fexact,
  v4 = res$us_v4 / res$us_fexact,
  v4_exact = res$us_v4_exact / res$us_fexact,
  sweep = res$us_sweep / res$us_fexact)
print(rt, row.names = FALSE, digits = 3)
cat('\nLargest |p - FEXACT| per routine:\n')
print(sapply(res[grep('^dev_', names(res))], max, na.rm = TRUE))
cat('\np-values rounded to 4 places vs published:\n')
print(data.frame(problem = res$problem, published = res$p_published,
  fexact = round(res$p_fexact, 4)), row.names = FALSE)

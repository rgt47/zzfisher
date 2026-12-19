## Search for m x c tables on which version 4 of the readable network
## kernel (.rxc_net_bound_cpp) is faster than raw FEXACT (the .Call
## that stats::fisher.test issues, R overhead stripped).
##
## These tables are SELECTED for the kernel's wins. The script
## records every candidate it screened, so the share of wins can be
## reported alongside them.
##
## Candidates: (1) published tables; (2) seeded random tables with
## equal row totals (equal group sizes), the regime in which version 4
## did best; (3) seeded random tables without tied margins.
## Screening: one solve of each routine; a candidate qualifies when
## FEXACT takes at least 1 ms and version 4 under 0.8 times FEXACT.
## Confirmation: interleaved repeated timing (15 replicates under
## 0.05 s, 5 under 1 s, otherwise 3); a table is confirmed when the
## median ratio is below 1.
##
## FEXACT's screening solve and the confirmation timings run in one
## worker process (a PSOCK node) that never forks; version 4's
## budgeted screening solve runs in a forked child of this process.
## Revised 2026-11-25: until then FEXACT was timed in this process
## after those forks, and FEXACT timed just after a fork measured
## about 13 microseconds more per call (2026-11-24,
## analysis/scripts/rxc_tree_profile/t2x_protocol2.R).
##
## Usage:
##   FISHER_O2_LIB=<lib> Rscript analysis/scripts/search_rxc_net_bound_wins.R
## Output: analysis/data/derived_data/rxc_net_bound_screen.csv,
##         analysis/data/derived_data/rxc_net_bound_wins.csv

o2_lib <- Sys.getenv('FISHER_O2_LIB')
stopifnot(nzchar(o2_lib))
library(fisherexacttestrx2, lib.loc = o2_lib)
k4 <- get('.rxc_net_bound_cpp', asNamespace('fisherexacttestrx2'))
suppressMessages({
  library(microbenchmark)
  library(parallel)
})
C_Fexact <- stats:::C_Fexact
fexact_raw <- function(xi, ws) .Call(C_Fexact, xi, c(-1, 100, 0), ws, 30L)
fexact_ws <- function(xi) {
  for (ws in c(2e5, 2e6, 2e7, 2e8)) {
    ok <- tryCatch({ fexact_raw(xi, ws); TRUE }, error = function(e) FALSE)
    if (ok) return(ws)
  }
  NA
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
timer <- makePSOCKcluster(1)
invisible(clusterCall(timer, function(lib) {
  suppressMessages(library(fisherexacttestrx2, lib.loc = lib))
  NULL
}, o2_lib))
## One timed FEXACT solve in the worker.
fexact_once <- function(dat, ws) {
  clusterCall(timer, function(dat, ws) {
    t0 <- proc.time()[['elapsed']]
    v <- .Call(stats:::C_Fexact, dat, c(-1, 100, 0), ws, 30L)
    list(p = v, secs = proc.time()[['elapsed']] - t0)
  }, dat, ws)[[1]]
}
## Interleaved medians (microseconds) of FEXACT and version 4 in the
## worker; each goes through one R function.
confirm <- function(dat, ws, reps) {
  clusterCall(timer, function(dat, ws, reps) {
    cf <- stats:::C_Fexact
    fexact_raw <- function(xi, ws) .Call(cf, xi, c(-1, 100, 0), ws, 30L)
    k4 <- get('.rxc_net_bound_cpp', asNamespace('fisherexacttestrx2'))
    mb <- microbenchmark::microbenchmark(fexact = fexact_raw(dat, ws),
      v4 = k4(dat), times = reps, control = list(order = 'random'))
    tapply(mb$time, mb$expr, stats::median) / 1e3
  }, dat, ws, reps)[[1]]
}

rand_tied <- function(m, c, rho) {
  y <- matrix(0L, m, c)
  for (i in 1:m) {
    draw <- sample.int(c, rho, replace = TRUE)
    for (j in 1:c) y[i, j] <- sum(draw == j)
  }
  y
}
rand_free <- function(m, c, n) {
  pr <- outer(rgamma(m, 2), rgamma(c, 2))
  matrix(as.integer(rmultinom(1, n, pr / sum(pr))), m, c)
}

## (1) Published tables.
published <- list(
  job_satisfaction = matrix(c(1, 2, 1, 0, 3, 3, 6, 1, 10, 10, 14, 9,
    6, 7, 12, 11), 4, 4),
  agresti_tonsils_like = matrix(c(19, 497, 29, 560, 24, 269), 2, 3))
cand <- lapply(names(published), function(nm)
  list(label = nm, kind = 'published', dat = published[[nm]]))

## (2) and (3) Seeded random tables.
set.seed(20261121L)
for (m in 4:7) for (cc in 4:6) for (rho in 4:7) for (r in 1:3) {
  cand[[length(cand) + 1L]] <- list(
    label = sprintf('tied_%dx%d_rho%d_%d', m, cc, rho, r), kind = 'tied',
    dat = rand_tied(m, cc, rho))
}
for (m in 4:7) for (cc in 4:6) for (n in c(25, 30, 35)) for (r in 1:2) {
  cand[[length(cand) + 1L]] <- list(
    label = sprintf('free_%dx%d_n%d_%d', m, cc, n, r), kind = 'free',
    dat = rand_free(m, cc, n))
}

screen <- list()
for (cd in cand) {
  dat <- cd$dat
  storage.mode(dat) <- 'integer'
  if (any(rowSums(dat) == 0L) || any(colSums(dat) == 0L)) next
  ws <- fexact_ws(dat)
  if (is.na(ws)) next
  fx <- fexact_once(dat, ws)
  if (fx$secs > 10) next
  s4 <- with_budget(function() k4(dat), max(10, 5 * fx$secs))
  screen[[length(screen) + 1L]] <- data.frame(label = cd$label,
    kind = cd$kind, m = nrow(dat), c = ncol(dat), n = sum(dat),
    workspace = ws, p_fexact = fx$p, s_fexact = fx$secs,
    s_v4 = if (is.null(s4)) NA else s4$secs,
    dev = if (is.null(s4)) NA else abs(s4$p - fx$p))
}
screen <- do.call(rbind, screen)
screen$ratio <- screen$s_v4 / screen$s_fexact
out_dir <- file.path('analysis', 'data', 'derived_data')
write.csv(screen, file.path(out_dir, 'rxc_net_bound_screen.csv'),
  row.names = FALSE)
stopifnot(max(screen$dev, na.rm = TRUE) < 1e-10)

cat(sprintf('Screened %d tables (%d tied, %d free, %d published).\n',
  nrow(screen), sum(screen$kind == 'tied'), sum(screen$kind == 'free'),
  sum(screen$kind == 'published')))
heavy <- screen[screen$s_fexact >= 1e-3, ]
cat(sprintf(paste0('With FEXACT >= 1 ms: %d tables; version 4 faster ',
  'in a single solve on %d (tied %d of %d, free %d of %d).\n'),
  nrow(heavy), sum(heavy$ratio < 1, na.rm = TRUE),
  sum(heavy$ratio < 1 & heavy$kind == 'tied', na.rm = TRUE),
  sum(heavy$kind == 'tied'),
  sum(heavy$ratio < 1 & heavy$kind == 'free', na.rm = TRUE),
  sum(heavy$kind == 'free')))
pub <- screen[screen$kind == 'published', ]
print(pub[, c('label', 'm', 'c', 'n', 's_fexact', 's_v4', 'ratio')],
  row.names = FALSE, digits = 3)

## Confirmation of the qualifying candidates, best screen ratio first.
qual <- heavy[!is.na(heavy$ratio) & heavy$ratio < 0.8, ]
qual <- qual[order(qual$ratio), ]
conf <- list()
for (k in seq_len(nrow(qual))) {
  cd <- cand[[which(vapply(cand, function(x) x$label, '') ==
    qual$label[k])]]
  dat <- cd$dat
  storage.mode(dat) <- 'integer'
  ws <- qual$workspace[k]
  reps <- if (qual$s_fexact[k] < 0.05) 15L else if
    (qual$s_fexact[k] < 1) 5L else 3L
  med <- confirm(dat, ws, reps)
  conf[[k]] <- data.frame(qual[k, c('label', 'kind', 'm', 'c', 'n',
    'p_fexact')], us_fexact = med[['fexact']], us_v4 = med[['v4']],
    ratio = med[['v4']] / med[['fexact']],
    row_totals = paste(rowSums(dat), collapse = ','),
    col_totals = paste(colSums(dat), collapse = ','),
    cells = paste(as.vector(dat), collapse = ','))
}
stopCluster(timer)
conf <- if (length(conf)) do.call(rbind, conf) else data.frame()
write.csv(conf, file.path(out_dir, 'rxc_net_bound_wins.csv'),
  row.names = FALSE)
cat(sprintf('\nConfirmed wins (median ratio < 1): %d of %d candidates\n',
  sum(conf$ratio < 1), nrow(conf)))
print(conf[conf$ratio < 1, c('label', 'm', 'c', 'n', 'p_fexact',
  'us_fexact', 'us_v4', 'ratio', 'row_totals')], row.names = FALSE,
  digits = 3)

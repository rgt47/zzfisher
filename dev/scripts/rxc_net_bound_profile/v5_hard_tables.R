## Version 5 on tables where FEXACT is documented to fail or to be
## slow, against FEXACT (fisher.test's C routine) and the lean
## network-only kernel as a second exact reference.
##
##   trap_5x4  R-help, 28 August 2015, 'Fisher's Test 5x4 table'
##             (https://stat.ethz.ch/pipermail/r-help/2015-August/431649.html):
##             trap type by arthropod class, n = 1,659; fisher.test
##             failed with FEXACT error 40 or 501 at every workspace
##             the poster tried.
##   rm06_2x18 Requena and Martin Ciudad (2006, CSDA 51:490-498,
##             p. 496): StatXact-5 took 1 h 2 min, their program 53 s.
##
## Version 5 and the lean kernel are run first, once each, each in a
## forked child killed after 600 s. They were first run in this
## process under setTimeLimit(), but version 5 checks for interrupts
## only between states, not inside the enumeration of one column's
## fills, and on the 5 x 4 table one such enumeration ran past the
## limit for over an hour (2026-11-25). Forking leaves the compiled
## kernels' times within 5% (check_timer_state.R). FEXACT is then tried at workspaces 2e5, 2e6, 2e7 and 2e8, each try
## in a forked child that is killed after 600 s: FEXACT never checks
## for interrupts, and a first version of this script, which ran it in
## this process, was still inside FEXACT after five hours. The fork
## comes after the kernels are timed, and FEXACT's times here are not
## compared with anything.
##
## usage: FISHER_O2_LIB=<lib> Rscript v5_hard_tables.R
## Output: analysis/data/derived_data/rxc_net_bound_profile/v5_hard_tables.csv
here <- dirname(normalizePath(sub('--file=', '',
  grep('--file=', commandArgs(FALSE), value = TRUE))))
out <- file.path(here, '..', '..', 'data', 'derived_data',
  'rxc_net_bound_profile')
o2 <- Sys.getenv('FISHER_O2_LIB')
stopifnot(nzchar(o2))
ns <- asNamespace(loadNamespace('fisherexacttestrx2', lib.loc = o2))
v5 <- get('.rxc_net_bound2_cpp', ns)
lean <- get('.rxc_net_bound_lean_cpp', ns)
tabs <- list(
  trap_5x4 = matrix(c(345, 77, 200, 154,
                      170, 54, 61, 58,
                      232, 19, 30, 5,
                      59, 5, 6, 5,
                      105, 11, 26, 37), nrow = 5, byrow = TRUE),
  rm06_2x18 = rbind(c(8, 6, 3, 8, 4, 6, 5, 3, 4, 3, 3, 5, 4, 3, 6, 3, 5, 7),
                    c(5, 7, 10, 4, 8, 6, 5, 5, 13, 14, 14, 10, 14, 15, 13,
                      15, 13, 6)))
stopifnot(sum(tabs$trap_5x4) == 1659)
# One FEXACT try in a forked child, killed after budget seconds.
fexact_try <- function(x, ws, budget = 600) {
  t0 <- proc.time()[['elapsed']]
  job <- parallel::mcparallel(tryCatch(
    stats::fisher.test(x, workspace = ws)$p.value,
    error = function(e) conditionMessage(e)))
  r <- parallel::mccollect(job, wait = FALSE, timeout = budget)
  if (is.null(r)) {
    tools::pskill(job$pid, tools::SIGKILL)
    suppressWarnings(try(parallel::mccollect(job), silent = TRUE))
    v <- sprintf('no result within %d s (killed)', budget)
  } else {
    v <- r[[1]]
  }
  list(v = v, s = proc.time()[['elapsed']] - t0)
}
rows <- list()
add <- function(nm, routine, r) {
  rows[[length(rows) + 1L]] <<- data.frame(table = nm, routine = routine,
    p = if (is.numeric(r$v)) r$v else NA,
    message = if (is.numeric(r$v)) '' else gsub('\\s+', ' ', r$v),
    seconds = r$s)
}
# One kernel solve in a forked child, killed after budget seconds;
# the elapsed time is measured inside the child.
kernel_try <- function(f, x, budget = 600) {
  t0 <- proc.time()[['elapsed']]
  job <- parallel::mcparallel({
    t1 <- proc.time()[['elapsed']]
    v <- tryCatch(f(x), error = function(e) conditionMessage(e))
    list(v = v, s = proc.time()[['elapsed']] - t1)
  })
  r <- parallel::mccollect(job, wait = FALSE, timeout = budget)
  if (is.null(r)) {
    tools::pskill(job$pid, tools::SIGKILL)
    suppressWarnings(try(parallel::mccollect(job), silent = TRUE))
    return(list(v = sprintf('no result within %d s (killed)', budget),
      s = proc.time()[['elapsed']] - t0))
  }
  r[[1]]
}
for (nm in names(tabs)) {
  x <- tabs[[nm]]
  storage.mode(x) <- 'integer'
  for (k in c('v5', 'lean')) add(nm, k, kernel_try(get(k), x))
}
for (nm in names(tabs)) {
  x <- tabs[[nm]]
  storage.mode(x) <- 'integer'
  for (ws in c(2e5, 2e6, 2e7, 2e8)) {
    r <- fexact_try(x, ws)
    add(nm, sprintf('fisher.test ws=%g', ws), r)
    if (is.numeric(r$v)) break
  }
}
res <- do.call(rbind, rows)
write.csv(res, file.path(out, 'v5_hard_tables.csv'), row.names = FALSE)
print(res[, c('table', 'routine', 'p', 'seconds')], digits = 6)
cat(substr(res$message[nzchar(res$message)], 1, 120), sep = '\n')

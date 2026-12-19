## The sequence of network versions timed together: versions 1 to 4
## (.rxc_net_simple_cpp, .rxc_net_simple2_cpp, .rxc_net_fast_cpp,
## .rxc_net_bound_cpp), the lean network-only kernel, version 5
## (.rxc_net_bound2_cpp) and raw FEXACT (smallest workspace that
## succeeds, from 2e5), from an optimized install of the package.
## For each table: one untimed solve of each routine, checked against
## FEXACT; then all routines that took under 1 s in that solve are
## timed in one microbenchmark call, interleaved in random order,
## medians. No process forks. A routine that took 1 s or more is
## recorded with its single-solve time and flagged.
##
## Tables: paper 06's 200 random tables (grid) and the six problems
## of Table 1 of Mehta and Patel (1983), from v5x_tables.R.
##
## usage: [ZZFISHER_LIB=<lib>] Rscript vseq_time.R [tag]
## Output (folder $ZZFISHER_BENCH_OUT, default results/ here): vseq_time[_tag].csv
tag <- commandArgs(TRUE)
tag <- if (length(tag)) paste0('_', tag[1]) else ''
here <- dirname(normalizePath(sub('--file=', '',
  grep('--file=', commandArgs(FALSE), value = TRUE))))
out <- Sys.getenv('ZZFISHER_BENCH_OUT', file.path(here, 'results'))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
o2 <- Sys.getenv('ZZFISHER_LIB', .libPaths()[1])
suppressMessages(library(microbenchmark))
ns <- asNamespace(loadNamespace('zzfisher', lib.loc = o2))
k_v1 <- get('.rxc_net_simple_cpp', ns)
k_v2 <- get('.rxc_net_simple2_cpp', ns)
k_v3 <- get('.rxc_net_fast_cpp', ns)
k_v4 <- get('.rxc_net_bound_cpp', ns)
k_lean <- get('.rxc_net_bound_lean_cpp', ns)
k_v5 <- get('.rxc_net_bound2_cpp', ns)
kern <- c('v1', 'v2', 'v3', 'v4', 'lean', 'v5')
source(file.path(here, 'v5x_tables.R'))
cls <- prof[grepl('^mp_', names(prof))]
all <- c(cls, grid)
set_of <- rep(c('classical', 'grid'), c(length(cls), length(grid)))
C_Fexact <- stats:::C_Fexact
fx <- function(x, ws) .Call(C_Fexact, x, c(-1, 100, 0), ws, 30L)
ws_of <- function(x) {
  for (ws in c(2e5, 2e6, 2e7, 2e8)) if (!is.na(tryCatch(fx(x, ws),
    error = function(e) NA))) return(ws)
  NA
}
res <- list()
for (t in seq_along(all)) {
  nm <- names(all)[t]
  x <- as_int(all[[nm]])
  ws <- ws_of(x)
  if (is.na(ws)) next
  p_ref <- fx(x, ws)
  once <- c()
  for (k in kern) {
    f <- get(paste0('k_', k))
    tt <- system.time(p <- f(x))[['elapsed']]
    stopifnot(abs(p - p_ref) < 1e-10)
    once[k] <- tt
  }
  fast <- kern[once < 1]
  t1 <- max(c(once[fast], system.time(fx(x, ws))[['elapsed']]))
  nt <- if (t1 > 0.02) 11L else if (t1 > 0.002) 31L else 201L
  ex <- c(list(fexact = quote(fx(x, ws))),
    lapply(fast, function(k) call(paste0('k_', k), quote(x))))
  names(ex) <- c('fexact', fast)
  for (e in ex) eval(e)
  mb <- suppressWarnings(microbenchmark(list = ex, times = nt,
    control = list(order = 'random')))
  med <- tapply(mb$time, mb$expr, median) / 1e3
  row <- data.frame(set = set_of[t], table = nm, m = nrow(x),
    c = ncol(x), n = sum(x), short = min(dim(x)),
    fexact = med[['fexact']])
  for (k in kern) {
    row[[k]] <- if (k %in% fast) med[[k]] else 1e6 * once[[k]]
    row[[paste0(k, '_single')]] <- !(k %in% fast)
  }
  res[[nm]] <- row
}
res <- do.call(rbind, res)
rownames(res) <- NULL
write.csv(res, file.path(out, sprintf('vseq_time%s.csv', tag)),
  row.names = FALSE)
cat(sprintf('%d tables; single-solve only: %s\n', nrow(res),
  paste(sapply(kern, function(k) sum(res[[paste0(k, '_single')]])),
    collapse = ' ')))
g <- res[res$set == 'grid', ]
for (k in kern) cat(sprintf('%-4s / FEXACT median %.2f; faster on %d of %d\n',
  k, median(g[[k]] / g$fexact), sum(g[[k]] < g$fexact), nrow(g)))

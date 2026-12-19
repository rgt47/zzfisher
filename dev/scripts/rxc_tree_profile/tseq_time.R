## The m x c tree routines timed together, for paper B: the frozen
## first-generation kernel (tree-rxc, .rxc_tree_memo_cpp), tree-rxc-dp
## after changes (i) to (vi) (t2x_base.cpp, the baseline of the speedup
## study), after the speedup study (t2r_base.cpp, the baseline of the
## C++ review), and as it now stands (.rxc_tree_dp_cpp), with raw
## FEXACT at the smallest workspace that succeeds from 2e5.
## For each table: one untimed solve of each routine, checked against
## FEXACT; routines under 1 s in that solve are then timed in one
## microbenchmark call, interleaved in random order, medians; slower
## ones keep their single-solve time and are flagged. No forks.
##
## Tables: the small and mid-sized tables of the speedup study's grid
## (t2x_tables.R: 3 x 3 to 5 x 5) and the six classical problems.
##
## usage (from this folder): FISHER_O2_LIB=<lib> Rscript tseq_time.R [tag]
## Output: analysis/data/derived_data/rxc_tree_profile/tseq_time[_tag].csv
tag <- commandArgs(TRUE)
tag <- if (length(tag)) paste0('_', tag[1]) else ''
here <- dirname(normalizePath(sub('--file=', '',
  grep('--file=', commandArgs(FALSE), value = TRUE))))
out <- file.path(here, '..', '..', 'data', 'derived_data',
  'rxc_tree_profile')
o2 <- Sys.getenv('FISHER_O2_LIB')
stopifnot(nzchar(o2))
suppressMessages(library(microbenchmark))
ns <- asNamespace(loadNamespace('fisherexacttestrx2', lib.loc = o2))
k_memo <- get('.rxc_tree_memo_cpp', ns)
k_now <- get('.rxc_tree_dp_cpp', ns)
Sys.setenv(PKG_CXXFLAGS = '-O2')
cache <- file.path(tempdir(), 'build')
Rcpp::sourceCpp(file.path(here, 't2x_base.cpp'), cacheDir = cache)
Rcpp::sourceCpp(file.path(here, 't2r_base.cpp'), cacheDir = cache)
k_dp1 <- t2x_base
k_dp2 <- t2r_base
kern <- c('memo', 'dp1', 'dp2', 'now')
source(file.path(here, 't2x_tables.R'))
cls <- fixed[grepl('^mp', names(fixed))]
gr <- keep(grid, c('small', 'mid'))
all <- c(cls, gr)
set_of <- rep(c('classical', 'grid'), c(length(cls), length(gr)))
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
    stopifnot(abs(p - p_ref) < 1e-9)
    once[k] <- tt
  }
  fast <- names(once)[once < 1]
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
    c = ncol(x), n = sum(x), size = size_of(x), fexact = med[['fexact']])
  for (k in kern) {
    row[[k]] <- if (k %in% fast) med[[k]] else
      if (k %in% names(once)) 1e6 * once[[k]] else NA
    row[[paste0(k, '_single')]] <- !(k %in% fast)
  }
  res[[nm]] <- row
}
res <- do.call(rbind, res)
rownames(res) <- NULL
write.csv(res, file.path(out, sprintf('tseq_time%s.csv', tag)),
  row.names = FALSE)
g <- res[res$set == 'grid', ]
for (k in kern) cat(sprintf('%-4s / FEXACT median %.2f; faster on %d of %d\n',
  k, median(g[[k]] / g$fexact, na.rm = TRUE),
  sum(g[[k]] < g$fexact, na.rm = TRUE), nrow(g)))

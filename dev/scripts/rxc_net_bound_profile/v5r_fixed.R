## C++ review copy of v5x_fixed.R: the unchanged kernel is v5r_base.cpp (the
## current src/rxc_net_bound2.cpp) and outputs carry the prefix v5r_.
## Per-call cost on trivial tables: FEXACT through .Call, the base
## kernel through its R closure, and the given variants. Medians of
## 5001 runs in ns.
## usage: Rscript v5r_fixed.R <name=file.cpp:export> ...
args <- commandArgs(TRUE)
here <- dirname(normalizePath(sub('--file=', '',
  grep('--file=', commandArgs(FALSE), value = TRUE))))
suppressMessages(library(microbenchmark))
Sys.setenv(PKG_CXXFLAGS = '-O2')
cache <- file.path(tempdir(), 'build')
Rcpp::sourceCpp(file.path(here, 'v5r_base.cpp'), cacheDir = cache)
kern <- list(base = v5r_base)
for (v in strsplit(args, '[=:]')) {
  Rcpp::sourceCpp(file.path(here, v[2]), cacheDir = cache)
  kern[[v[1]]] <- get(v[3])
}
for (k in names(kern)) assign(paste0('k_', k), kern[[k]])
C_Fexact <- stats:::C_Fexact
fx <- function(x) .Call(C_Fexact, x, c(-1, 100, 0), 2e5, 30L)
tabs <- list(t2x2 = matrix(c(1L, 0L, 0L, 1L), 2),
  t3x3a = matrix(c(1L, 0L, 0L, 0L, 1L, 0L, 0L, 0L, 1L), 3),
  t3x3b = matrix(c(2L, 1L, 0L, 1L, 2L, 1L, 0L, 1L, 2L), 3),
  t3x3c = matrix(c(5L, 2L, 1L, 2L, 6L, 3L, 1L, 3L, 7L), 3))
for (nm in names(tabs)) {
  x <- tabs[[nm]]
  ex <- c(list(fexact = quote(fx(x))), lapply(names(kern), function(k)
    call(paste0('k_', k), quote(x))))
  names(ex) <- c('fexact', names(kern))
  mb <- suppressWarnings(microbenchmark(list = ex, times = 5001L))
  cat(nm, ''); print(round(tapply(mb$time, mb$expr, median)))
}

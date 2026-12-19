## Per-call overhead: version 5 (stage 6) and raw FEXACT on three
## trivial tables (2 x 2 and 3 x 3); medians of 2001 runs, in us.
## usage: Rscript v5_fixed.R
suppressMessages(library(microbenchmark))
Sys.setenv(PKG_CXXFLAGS = '-O2')
here <- dirname(normalizePath(sub('--file=', '',
  grep('--file=', commandArgs(FALSE), value = TRUE))))
Rcpp::sourceCpp(file.path(here, 'v5_stage6.cpp'),
  cacheDir = file.path(tempdir(), 'build'))
C_Fexact <- stats:::C_Fexact
fx <- function(x) .Call(C_Fexact, x, c(-1, 100, 0), 2e5, 30L)
for (x in list(matrix(c(1L, 0L, 0L, 1L), 2), matrix(c(1L,0L,0L,0L,1L,0L,0L,0L,1L), 3),
  matrix(c(2L,1L,0L,1L,2L,1L,0L,1L,2L), 3))) {
  mb <- suppressWarnings(microbenchmark(fexact = fx(x), v5 = v5_s6(x), times = 2001))
  print(round(tapply(mb$time, mb$expr, median) / 1e3, 2))
}

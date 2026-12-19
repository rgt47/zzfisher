## Loops one kernel on one table group for a fixed time, for sampling
## with prof.sh.
## usage: Rscript loop.R <kernel: v4 | v4_noinl | v5> <group: mp6 |
##   small | mid> <seconds>
args <- commandArgs(TRUE)
here <- dirname(normalizePath(sub('--file=', '',
  grep('--file=', commandArgs(FALSE), value = TRUE))))
Sys.setenv(PKG_CXXFLAGS = '-O2 -g -fno-omit-frame-pointer')
src <- c(v4 = 'v4_plain.cpp', v4_noinl = 'v4_noinl.cpp',
  v5 = 'v5_stage6.cpp')[[args[1]]]
Rcpp::sourceCpp(file.path(here, src),
  cacheDir = file.path(tempdir(), args[1]))
kern <- if (args[1] == 'v5') v5_s6 else v4_plain
source(file.path(here, 'tables.R'))
grp <- switch(args[2],
  mp6 = tabs['mp_mp6'],
  small = tabs[grepl('^free_(3x3|3x4|4x3|4x4)', names(tabs))],
  mid = tabs[grepl('^free_(5x5|6x5|6x6)', names(tabs))])
cat('ready\n')
t0 <- Sys.time()
while (as.numeric(Sys.time() - t0, units = 'secs') < as.numeric(args[3]))
  for (x in grp) kern(x)

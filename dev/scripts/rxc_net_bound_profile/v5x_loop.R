## Loops one kernel over one table group for a fixed time, for
## sampling with v5x_prof.sh.
## usage: Rscript v5x_loop.R <file.cpp> <export> <group> <seconds>
##   group: side3 (grid tables with shorter side 3), side3c3, side3c4,
##          big (grid tables with shorter side >= 5), mp6, heavy
args <- commandArgs(TRUE)
here <- dirname(normalizePath(sub('--file=', '',
  grep('--file=', commandArgs(FALSE), value = TRUE))))
Sys.setenv(PKG_CXXFLAGS = '-O2 -g -fno-omit-frame-pointer')
Rcpp::sourceCpp(file.path(here, args[1]),
  cacheDir = file.path(tempdir(), 'prof'))
kern <- get(args[2])
source(file.path(here, 'v5x_tables.R'))
sh <- sapply(grid, function(x) min(dim(x)))
lg <- sapply(grid, function(x) max(dim(x)))
set.seed(20261125L)
grp <- switch(args[3],
  side3 = grid[sh == 3], side3c3 = grid[sh == 3 & lg == 3],
  side3c4 = grid[sh == 3 & lg == 4], big = grid[sh >= 5],
  mp6 = prof['mp_mp6'],
  heavy = list(rand_free(6, 6, 60), rand_free(7, 7, 50)))
grp <- lapply(grp, as_int)
cat('ready\n')
t0 <- Sys.time()
while (as.numeric(Sys.time() - t0, units = 'secs') < as.numeric(args[4]))
  for (x in grp) kern(x)

## Loops a kernel over a group of tables for the sampler (t2x_prof.sh).
## The build has frame pointers and no inlining, so that functions
## appear under their own names.
## usage: Rscript t2x_loop.R <file.cpp> <export> <group> <seconds>
##   group: a size (3x3, 3x4, 3x5, 4x4, 4x5, 5x5) of the grid and
##          sparse sets
args <- commandArgs(TRUE)
here <- dirname(normalizePath(sub('--file=', '', grep('--file=',
  commandArgs(FALSE), value = TRUE))))
Sys.setenv(PKG_CXXFLAGS = '-O2 -g -fno-omit-frame-pointer -fno-inline')
d0 <- file.path(tempdir(), 'noinline')
Rcpp::sourceCpp(file.path(here, args[1]), cacheDir = d0)
source(file.path(here, 't2x_tables.R'))
tabs <- c(grid, sparse)
tabs <- lapply(tabs[sapply(tabs, size_of) == args[3]], as_int)
fn <- get(args[2])
cat('ready\n'); t0 <- Sys.time()
while (as.numeric(Sys.time() - t0, units = 'secs') < as.numeric(args[4]))
  for (x in tabs) fn(x)

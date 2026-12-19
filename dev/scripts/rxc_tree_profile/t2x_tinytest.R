## Runs the cases of inst/tinytest/test_rxc_tree_dp.R with the kernel
## under test replaced by a snapshot (the frozen first-generation
## kernel and everything else come from the installed package).
## usage: FISHER_O2_LIB=<lib> Rscript t2x_tinytest.R <file.cpp> <export>
args <- commandArgs(TRUE)
here <- dirname(normalizePath(sub('--file=', '', grep('--file=',
  commandArgs(FALSE), value = TRUE))))
o2 <- Sys.getenv('FISHER_O2_LIB'); stopifnot(nzchar(o2))
library(fisherexacttestrx2, lib.loc = o2)
Sys.setenv(PKG_CXXFLAGS = '-O2')
Rcpp::sourceCpp(file.path(here, args[1]),
  cacheDir = file.path(tempdir(), 'build'))
src <- readLines(file.path(here, '..', '..', '..', 'inst', 'tinytest',
  'test_rxc_tree_dp.R'))
i <- grep('^dp <- fisherexacttestrx2:::\\.rxc_tree_dp_cpp$', src)
stopifnot(length(i) == 1)
src[i] <- sprintf('dp <- %s', args[2])
f <- file.path(tempdir(), 'test_t2x.R'); writeLines(src, f)
r <- tinytest::run_test_file(f, verbose = 0)
print(r)
cat(sprintf('%d results, %d passed\n', length(r), sum(sapply(r, isTRUE))))
if (!all(sapply(r, isTRUE))) quit(status = 1)

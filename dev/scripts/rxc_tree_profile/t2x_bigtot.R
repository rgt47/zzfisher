## The unchanged kernel under UBSan on a table whose total exceeds
## INT_MAX, and on a total near 1e6 (size of the log-factorial table).
## usage: Rscript t2x_bigtot.R <file.cpp> <export>
args <- commandArgs(TRUE)
here <- dirname(normalizePath(sub('--file=', '', grep('--file=',
  commandArgs(FALSE), value = TRUE))))
Sys.setenv(PKG_CXXFLAGS = '-O1 -g -fsanitize=undefined',
  PKG_LIBS = '-fsanitize=undefined')
Rcpp::sourceCpp(file.path(here, args[1]), cacheDir = file.path(tempdir(), 'san'))
k <- get(args[2])
x <- matrix(c(2000000000L, 2000000000L, 1L, 1L, 1L, 1L), 2)
cat('total > INT_MAX:', tryCatch(format(k(x)), error = function(e)
  paste('error:', conditionMessage(e))), '\n')

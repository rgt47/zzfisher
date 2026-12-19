Sys.setenv(PKG_CXXFLAGS = '-O2')
d <- '<scratch>/review_B2'
Rcpp::sourceCpp(file.path(d, 'b2_noins.cpp'), cacheDir = file.path(d, 'build'))
x <- rbind(c(8, 6, 3, 8, 4, 6, 5, 3, 4, 3, 3, 5, 4, 3, 6, 3, 5, 7),
  c(5, 7, 10, 4, 8, 6, 5, 5, 13, 14, 14, 10, 14, 15, 13, 15, 13, 6))
storage.mode(x) <- 'integer'
setTimeLimit(elapsed = 60)
tm <- system.time(p <- b2_noins(x))
cat('NetTree without the short-run insertion path: seconds',
  tm[['elapsed']], ' p', format(p, digits = 16), '\n')

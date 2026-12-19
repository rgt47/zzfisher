Sys.setenv(PKG_CXXFLAGS = '-O2')
d <- '<scratch>/review_B2'
src <- '<workspace>/src'
Rcpp::sourceCpp(file.path(src, 'rxc_net_bound_lean.cpp'),
  cacheDir = file.path(d, 'build'))
x <- rbind(c(8, 6, 3, 8, 4, 6, 5, 3, 4, 3, 3, 5, 4, 3, 6, 3, 5, 7),
  c(5, 7, 10, 4, 8, 6, 5, 5, 13, 14, 14, 10, 14, 15, 13, 15, 13, 6))
storage.mode(x) <- 'integer'
tm <- system.time(r <- .rxc_net_bound_lean_cpp(x, TRUE))
cat('seconds', tm[['elapsed']], ' p', format(r$p, digits = 16), '\n')
print(cbind(layer = seq_len(nrow(r$layers)) - 1, col = sort(colSums(x)),
  r$layers))
saveRDS(r, file.path(d, 'lean_2x18.rds'))

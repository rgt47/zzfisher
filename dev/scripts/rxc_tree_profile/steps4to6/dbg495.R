S <- '<scratch>'
src <- readLines(file.path(S, 'step4/rxc_s5dbg.cpp'))
src <- sub('Rcpp::export\\(name = "\\.rxc_tree_dp_cpp"\\)', 'Rcpp::export', src)
src <- sub('double rxc_tree_dp_cpp\\(', 'double k_dbg(', src)
writeLines(src, file.path(S, 'step4/build/k_dbg.cpp'))
Rcpp::sourceCpp(file.path(S, 'step4/build/k_dbg.cpp'))
set.seed(7)
for (it in 1:495) {
  m <- sample(2:6, 1); cc <- sample(2:6, 1); n <- sample(4:30, 1)
  r <- as.integer(rmultinom(1, n, rep(1, m)))
  cm <- as.integer(rmultinom(1, n, rep(1, cc)))
  d <- r2dtable(1, r, cm)[[1]]
  if (it %in% c(115, 495) || (it %% 40 == 0 && m * cc <= 20)) { cat('case', it, ''); k_dbg(d) }
}

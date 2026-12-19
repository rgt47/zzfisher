S <- '<scratch>'
Rcpp::sourceCpp(file.path(S, 'step4/build/k_s8.cpp'))
set.seed(31)
out <- c()
for (k in 1:12) {
  m <- sample(5:7, 1); cc <- sample(3:4, 1); rr <- sample(2:4, 1)
  r <- rep(rr, m); r[1] <- r[1] + sample(0:2, 1)
  cm <- as.integer(rmultinom(1, sum(r), rep(1, cc)))
  d <- r2dtable(1, r, cm)[[1]]
  f <- file.path(S, 'step4', sprintf('blk_%02d.txt', k))
  write.table(d, f, row.names = FALSE, col.names = FALSE)
  out <- c(out, sprintf('%s %.17g', f, k_s8(d)))
}
writeLines(out, file.path(S, 'step4', 'blocks_dp.txt'))

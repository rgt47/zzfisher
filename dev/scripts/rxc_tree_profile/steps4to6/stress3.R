S <- '<scratch>'
library(fisherexacttestrx2, lib.loc = file.path(S, 'o2lib'))
ns <- asNamespace('fisherexacttestrx2')
memo <- get('.rxc_tree_memo_cpp', ns); dp <- get('.rxc_tree_dp_cpp', ns)
set.seed(20261125)
res <- vector('list', 600)
for (k in 1:600) {
  m <- sample(3:6, 1); cc <- sample(3:6, 1); n <- sample(15:40, 1)
  r <- as.integer(rmultinom(1, n, rep(1, m))); cm <- as.integer(rmultinom(1, n, rep(1, cc)))
  d <- r2dtable(1, r, cm)[[1]]
  a <- dp(d); b <- NA_real_; f <- fisher.test(d, workspace = 2e8)$p.value
  res[[k]] <- data.frame(k = k, m = m, c = cc, n = n, dp = a, memo = b, fisher = f)
}
res <- do.call(rbind, res)
res$dp_f <- abs(res$dp - res$fisher) / res$fisher
res$memo_f <- abs(res$memo - res$fisher) / res$fisher
res$dp_memo <- abs(res$dp - res$memo) / res$memo
write.csv(res, file.path(S, 'step4', 'stress2.csv'), row.names = FALSE)
print(sapply(res[c('dp_f', 'memo_f', 'dp_memo')], quantile, c(.5, .9, .99, 1)))
print(head(res[order(-res$dp_f), ], 8), digits = 15)
cat('min p', min(res$dp), '\n')

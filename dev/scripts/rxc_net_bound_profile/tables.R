## Profiling table set: the six problems of Mehta and Patel (1983),
## Table 1, and random tables with untied margins drawn by paper 06's
## 'free' generator (benchmark_rxc_net_bound.R) at its nine sizes.
mp <- list(
  mp1 = matrix(c(1,1,1,0,0,0,1,3,3, 4,4,4,4,4,4,4,1,1),
               nrow = 2, byrow = TRUE),
  mp2 = matrix(c(2,0,1,2,6, 1,3,1,1,1, 1,0,3,1,0, 1,2,1,2,0),
               nrow = 4, byrow = TRUE),
  mp3 = matrix(c(2,0,1,2,6,5, 1,3,1,1,1,2, 1,0,3,1,0,0,
                 1,2,1,2,0,0), nrow = 4, byrow = TRUE),
  mp4 = matrix(c(1,1,1,0,0,0,1,2,4, 4,4,4,5,5,5,6,5,0,
                 1,1,1,0,0,0,1,2,4), nrow = 3, byrow = TRUE),
  mp5 = matrix(c(1,2,2,1,1,0, 2,0,0,2,3,0, 0,1,1,1,2,7,
                 1,1,2,0,0,0, 0,1,1,1,1,0), nrow = 5, byrow = TRUE),
  mp6 = matrix(c(1,2,2,1,1,0,1, 2,0,0,2,3,0,0, 0,1,1,1,2,7,3,
                 1,1,2,0,0,0,1, 0,1,1,1,1,0,0), nrow = 5, byrow = TRUE))
rand_free <- function(m, c, n) {
  pr <- outer(rgamma(m, 2), rgamma(c, 2))
  matrix(as.integer(rmultinom(1, n, pr / sum(pr))), m, c)
}
specs <- list(c(3, 3, 40), c(4, 3, 36), c(5, 3, 35), c(3, 4, 40),
  c(4, 4, 30), c(6, 4, 30), c(5, 5, 30), c(6, 5, 30), c(6, 6, 28))
set.seed(20261123)
free <- list()
for (s in specs) {
  k <- 0
  while (k < 5) {
    x <- rand_free(s[1], s[2], s[3])
    if (any(rowSums(x) == 0L) || any(colSums(x) == 0L)) next
    k <- k + 1
    free[[sprintf('free_%dx%d_%d', s[1], s[2], k)]] <- x
  }
}
tabs <- c(setNames(mp, paste0('mp_', names(mp))), free)
tabs <- lapply(tabs, function(x) { storage.mode(x) <- 'integer'; x })

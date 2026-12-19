## Gaps between distinct log-weights in one stored list: the six
## largest columns of the 2 x 18 table, classes merged only when their
## log-weights differ by less than 1e-12.
cs <- c(17, 18, 18, 18, 18, 19); r1 <- 86
lf <- lfactorial(0:20)
U <- 0; Q <- 0
for (t in cs) {
  y <- 0:t; w <- -lf[y + 1] - lf[t - y + 1]
  U2 <- rep(U, each = t + 1) + y; Q2 <- rep(Q, each = t + 1) + w
  ok <- U2 <= r1; U2 <- U2[ok]; Q2 <- Q2[ok]
  o <- order(U2, Q2); U2 <- U2[o]; Q2 <- Q2[o]
  keep <- c(TRUE, diff(U2) != 0 | diff(Q2) > 1e-12)
  U <- U2[keep]; Q <- Q2[keep]
}
d <- diff(Q)[diff(U) == 0]
cat('classes', length(Q), ' states', length(unique(U)),
  ' range of log-weight', diff(range(Q)), '\n')
br <- c(0, 1e-12, 1e-11, 1e-10, 1e-9, 1e-8, 1e-7, 3.45254e-7, 1e-6, Inf)
print(table(cut(d, br, right = FALSE)))
cat('smallest gaps:', format(head(sort(d), 6), digits = 3), '\n')

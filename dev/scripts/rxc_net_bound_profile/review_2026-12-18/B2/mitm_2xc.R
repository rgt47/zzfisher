## Meet in the middle for a 2 x c table: untrimmed class lists of two
## column subsets, joined by sorted lists and prefix sums.
x <- rbind(c(8, 6, 3, 8, 4, 6, 5, 3, 4, 3, 3, 5, 4, 3, 6, 3, 5, 7),
  c(5, 7, 10, 4, 8, 6, 5, 5, 13, 14, 14, 10, 14, 15, 13, 15, 13, 6))
args <- commandArgs(TRUE)
nA <- if (length(args)) as.integer(args[1]) else 9L
tol <- 3.45254e-7
cs <- sort(colSums(x)); r1 <- min(rowSums(x)); n <- sum(x)
lf <- lfactorial(0:n)
room <- log1p(tol) - sum(lf[x + 1])
logK <- sum(lf[rowSums(x) + 1]) + sum(lf[cs + 1]) - lf[n + 1]
## distribution of (units in row 1, log-weight) over a set of columns
half <- function(tt, cap = 8e7) {
  U <- 0; Q <- 0; C <- 1; sizes <- c(); arr <- c()
  for (t in tt) {
    y <- 0:t; w <- -lf[y + 1] - lf[t - y + 1]
    if (length(U) * (t + 1) > cap) return(list(sizes = sizes, arr = arr))
    U2 <- rep(U, each = t + 1) + y
    keep <- U2 <= r1
    Q2 <- (rep(Q, each = t + 1) + w)[keep]
    C2 <- rep(C, each = t + 1)[keep]; U2 <- U2[keep]
    arr <- c(arr, length(U2))
    key <- U2 * 1e13 + round(-Q2 * 1e10)
    o <- order(key); key <- key[o]
    first <- c(TRUE, diff(key) != 0)
    g <- cumsum(first)
    C <- as.numeric(rowsum(C2[o], g, reorder = FALSE))
    U <- U2[o][first]; Q <- Q2[o][first]
    sizes <- c(sizes, length(U))
  }
  list(U = U, Q = Q, C = C, sizes = sizes, arr = arr)
}
t0 <- proc.time()[['elapsed']]
A <- half(cs[seq_len(nA)]); B <- half(rev(cs)[seq_len(length(cs) - nA)])
t1 <- proc.time()[['elapsed']]
cat('split', nA, '| A sizes', A$sizes, '\n A arrivals', A$arr, '\n')
cat('B sizes', B$sizes, '\n B arrivals', B$arr, '\n')
if (is.null(A$U) || is.null(B$U)) quit(save = 'no')
p <- 0; pairs <- 0
for (u in 0:r1) {
  ia <- which(A$U == u); ib <- which(B$U == r1 - u)
  if (!length(ia) || !length(ib)) next
  qb <- B$Q[ib]; ob <- order(qb); qb <- qb[ob]
  pre <- c(0, cumsum(B$C[ib][ob] * exp(qb)))
  k <- findInterval(room - A$Q[ia], qb)
  p <- p + sum(A$C[ia] * exp(A$Q[ia]) * pre[k + 1])
  pairs <- pairs + length(ia) + length(ib)
}
p <- p * exp(logK)
t2 <- proc.time()[['elapsed']]
cat('p', format(p, digits = 16), ' rel diff from lean',
  format((p - 0.05157180165108926) / 0.05157180165108926, digits = 3),
  '\n build s', t1 - t0, ' join s', t2 - t1, ' join list entries', pairs,
  '\n')

## Class identity by keys on the stored list of gaps.R: fixed-point
## prime key, two random integer forms of the prime exponents, and q.
cs <- c(17, 18, 18, 18, 18, 19); r1 <- 86
pr <- c(2, 3, 5, 7, 11, 13, 17, 19)
ex <- function(v) vapply(pr, function(p) {
  e <- 0; q <- p; while (q <= v) { e <- e + v %/% q; q <- q * p }; e }, 1)
E <- t(vapply(0:19, ex, numeric(8)))          # exponents of v!
set.seed(1)
Lp <- round(log(pr) * 2^40)
m1 <- floor(runif(8) * 2^30); m2 <- floor(runif(8) * 2^30)
kf <- as.numeric(E %*% Lp); k1 <- as.numeric(E %*% m1)
k2 <- as.numeric(E %*% m2); es <- rowSums(E)
lf <- lfactorial(0:20)
U <- 0; Q <- 0; KF <- 0; K1 <- 0; K2 <- 0; S <- 0
for (t in cs) {
  y <- 0:t; n1 <- t + 1
  add <- function(x, tab) rep(x, each = n1) + tab[y + 1] + tab[t - y + 1]
  U2 <- rep(U, each = n1) + y; ok <- U2 <= r1
  Q2 <- (rep(Q, each = n1) - lf[y + 1] - lf[t - y + 1])[ok]
  F2 <- add(KF, kf)[ok]; A2 <- add(K1, k1)[ok]; B2 <- add(K2, k2)[ok]
  S2 <- add(S, es)[ok]; U2 <- U2[ok]
  o <- order(U2, A2, B2)
  keep <- c(TRUE, diff(U2[o]) != 0 | diff(A2[o]) != 0 | diff(B2[o]) != 0)
  i <- o[keep]
  U <- U2[i]; Q <- Q2[i]; KF <- F2[i]; K1 <- A2[i]; K2 <- B2[i]; S <- S2[i]
}
nd <- function(a, b) sum(!duplicated(data.frame(a, b)))
cat('classes by the two random forms:', length(U), '\n')
cat('distinct (state, fixed-point key):', nd(U, KF), '\n')
o <- order(U, Q)
cat('distinct (state, q) at 1e-12:',
  sum(c(TRUE, diff(U[o]) != 0 | diff(Q[o]) > 1e-12)), '\n')
cat('largest sum of prime exponents:', max(S),
  ' bound on |key / 2^40 - q|:', max(S) * 2^-41, '\n')
cat('largest observed |key / 2^40 + q|:', max(abs(KF / 2^40 + Q)), '\n')

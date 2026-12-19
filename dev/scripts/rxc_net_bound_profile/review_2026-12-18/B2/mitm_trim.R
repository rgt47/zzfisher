## 2 x c table: forward network with exact bounds and settlement on the
## first c - k columns, untrimmed stored distribution of the last k
## columns, joined by sorted lists and prefix sums.
## usage: Rscript mitm_trim.R <table> <k>
args <- commandArgs(TRUE)
which_tab <- args[1]; k <- as.integer(args[2])
x18 <- rbind(c(8, 6, 3, 8, 4, 6, 5, 3, 4, 3, 3, 5, 4, 3, 6, 3, 5, 7),
  c(5, 7, 10, 4, 8, 6, 5, 5, 13, 14, 14, 10, 14, 15, 13, 15, 13, 6))
x <- switch(which_tab, full = x18, sub12 = x18[, 1:12],
  sub10 = x18[, c(1:6, 9:12)])
tol <- 3.45254e-7
cs <- sort(colSums(x)); r1 <- min(rowSums(x)); n <- sum(x); nc <- length(cs)
lf <- lfactorial(0:n)
room <- log1p(tol) - sum(lf[x + 1])
logK <- sum(lf[rowSums(x) + 1]) + sum(lf[cs + 1]) - lf[n + 1]
h <- function(t) { y <- 0:t; -lf[y + 1] - lf[t - y + 1] }
## hi[[j]][d + 1], lo: extremes over columns j..nc with d units in row 1
hi <- lo <- vector('list', nc + 1)
hi[[nc + 1]] <- lo[[nc + 1]] <- c(0, rep(NA, r1))
for (j in nc:1) {
  w <- h(cs[j]); a <- rep(-Inf, r1 + 1); b <- rep(Inf, r1 + 1)
  for (y in 0:min(cs[j], r1)) {
    idx <- (y:r1) + 1
    a[idx] <- pmax(a[idx], w[y + 1] + hi[[j + 1]][idx - y], na.rm = TRUE)
    b[idx] <- pmin(b[idx], w[y + 1] + lo[[j + 1]][idx - y], na.rm = TRUE)
  }
  a[!is.finite(a)] <- NA; b[!is.finite(b)] <- NA
  hi[[j]] <- a; lo[[j]] <- b
}
dedupe <- function(U, Q, C) {
  key <- U * 1e13 + round(-Q * 1e10)
  o <- order(key); key <- key[o]
  first <- c(TRUE, diff(key) != 0)
  list(U = U[o][first], Q = Q[o][first],
    C = as.numeric(rowsum(C[o], cumsum(first), reorder = FALSE)))
}
t0 <- proc.time()[['elapsed']]
## forward, columns 1..nc-k
p <- 0; U <- 0; Q <- 0; C <- 1; fw <- NULL
for (j in seq_len(nc - k)) {
  t <- cs[j]; w <- h(t)
  U2 <- rep(U, each = t + 1) + 0:t
  Q2 <- rep(Q, each = t + 1) + w; C2 <- rep(C, each = t + 1)
  d <- r1 - U2; Trem <- sum(cs[-seq_len(j)])
  ok <- d >= 0 & d <= Trem
  U2 <- U2[ok]; Q2 <- Q2[ok]; C2 <- C2[ok]; d <- d[ok]
  inS <- Q2 + hi[[j + 1]][d + 1] <= room
  out <- Q2 + lo[[j + 1]][d + 1] > room
  lmass <- lchoose(Trem, d) - sum(lf[cs[-seq_len(j)] + 1])
  p <- p + sum(C2[inS] * exp(Q2[inS] + lmass[inS]))
  cy <- !(inS | out)
  z <- dedupe(U2[cy], Q2[cy], C2[cy])
  fw <- rbind(fw, data.frame(layer = j, arrivals = length(U2),
    settled = sum(inS), dropped = sum(out), carried = sum(cy),
    classes = length(z$U)))
  U <- z$U; Q <- z$Q; C <- z$C
}
t1 <- proc.time()[['elapsed']]
## stored distribution of the last k columns, untrimmed
V <- 0; G <- 0; D <- 1; bw <- NULL
for (j in rev(seq_len(nc))[seq_len(k)]) {
  t <- cs[j]; w <- h(t)
  V2 <- rep(V, each = t + 1) + 0:t
  ok <- V2 <= r1
  z <- dedupe(V2[ok], (rep(G, each = t + 1) + w)[ok],
    rep(D, each = t + 1)[ok])
  bw <- rbind(bw, data.frame(col = j, arrivals = sum(ok),
    classes = length(z$U)))
  V <- z$U; G <- z$Q; D <- z$C
}
t2 <- proc.time()[['elapsed']]
join <- 0
for (u in unique(U)) {
  ia <- which(U == u); ib <- which(V == r1 - u)
  if (!length(ib)) next
  qb <- G[ib]; ob <- order(qb); qb <- qb[ob]
  pre <- c(0, cumsum(D[ib][ob] * exp(qb)))
  p <- p + sum(C[ia] * exp(Q[ia]) * pre[findInterval(room - Q[ia], qb) + 1])
  join <- join + length(ia) + length(ib)
}
p <- p * exp(logK)
t3 <- proc.time()[['elapsed']]
print(fw, row.names = FALSE); print(bw, row.names = FALSE)
cat('table', which_tab, ' k', k, ' p', format(p, digits = 16), '\n')
cat('forward carried', sum(fw$carried), ' backward arrivals',
  sum(bw$arrivals), ' join entries', join, '\n')
cat('seconds: forward', t1 - t0, ' backward', t2 - t1, ' join', t3 - t2, '\n')
if (which_tab != 'full') {
  pf <- fisher.test(x, workspace = 2e8)$p.value
  cat('fisher.test', format(pf, digits = 16), ' rel diff', (p - pf) / pf, '\n')
} else cat('rel diff from lean kernel',
  (p - 0.05157180165108926) / 0.05157180165108926, '\n')

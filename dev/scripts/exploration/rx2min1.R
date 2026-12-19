# this trv function goes both left and right
trv <- function(k, dec, x, C, y, pv, R, r, obs, cns, xlo, xup, xc, inc) {
  if (k == r) {
    y[r] <- C
    p <- exp(cns - sum(lgamma(y + 1))- sum(lgamma(R-y+1)))
    if (p - obs > .Machine$double.eps^0.5) 
      pv <- pv - p
    return(pv)
  }
  C0 <- C
  y0 <- y
  if (dec){
  xlo <- max(0, C - sum(R[(k + 1):r]))
  xup <- min(R[k], C)
  xc <- x <- floor((xlo + xup)/2)
  inc <- 1
  }
  if (x > xup) {
    x <- xc-1
  inc <- -1
  }
    if (x < xlo)
    return(pv)
  y[k] <- x
  C <- C - x
  pv <- trv(k + 1, 1, 0, C, y, pv, R, r, obs, cns, xlo, xup, xc, inc)
  pv <- trv(k, 0, x + inc, C0, y0, pv, R, r, obs, cns, xlo, xup, xc, inc)
  return(pv)
}
rx2min <- function(dat) {
  r <- nrow(dat)
  R <- apply(dat, 1, sum)
  C <- apply(dat, 2, sum)
  cns <- sum(lgamma(R + 1)) + sum(lgamma(C + 1)) - lgamma(sum(dat) + 1)
  obs <- exp(cns - sum(lgamma(dat + 1)))
  pv <- trv(1, 1, 0, C[1], dat[,1], 1, R, r, obs, cns, 0, R[1], 0, 1)
  return(pv)
}
dat <- structure(c(0, 0, 3, 0, 2, 1, 3, 1), .Dim = c(4L, 2L))
dat <-structure(c(0L, 2L, 0L, 3L, 1L, 0L, 2L, 0L), .Dim = c(4L, 2L))
pv = rx2min(dat)

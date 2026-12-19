trv <- function(k, dec, x, C, y, pv, R, r, obs, cns, xlo, xup) {
  if (k == r) {
    y[r] <- C
    p <- exp(cns - sum(lgamma(y + 1))- sum(lgamma(R-y+1)))
    if (p - obs > .Machine$double.eps^0.5){ 
      pv <- pv - p}
    return(pv)
  }
  C0 <- C
  y0 <- y
  if (dec){
  xlo <- max(0, C - sum(R[(k + 1):r]))
  xup <- min(R[k], C)
  x = xlo
  }
  if (x > xup) 
    return(pv)
  y[k] <- x
  C <- C - x
  pv <- trv(k + 1, 1, 0, C, y, pv, R, r, obs, cns, xlo, xup)
  pv <- trv(k, 0, x + 1, C0, y0, pv, R, r, obs, cns, xlo, xup)
  return(pv)
}
rx2min <- function(dat) {
  r <- nrow(dat)
  R <- apply(dat, 1, sum)
  print(R)
  C <- apply(dat, 2, sum)
  print(C)
  lrr = lgamma(R+1)
  print(lrr)
  cns <- sum(lgamma(R + 1)) + sum(lgamma(C + 1)) - lgamma(sum(dat) + 1)
  ltot = lgamma(sum(dat) + 1)
  print(ltot)
  cat("cns = ");print(cns)
  foo = lgamma(dat+1)
  cat("foo = "); print(foo)
  obs <- exp(cns - sum(lgamma(dat + 1)))
  print(obs)
  pv <- trv(1, 1, 0, C[1], dat[,1], 1, R, r, obs, cns, 0, R[1])
  return(pv)
}
#dat <-structure(c(0L, 1L, 0L, 0L, 1L, 2L, 1L, 1L), .Dim = c(4L, 2L))
#dat <-structure(c(0L, 2L, 0L, 3L, 1L, 0L, 2L, 0L), .Dim = c(4L, 2L))
dat <- structure(c(3L, 0L, 1L, 1L, 0L, 2L, 4L, 1L), .Dim = c(4L, 2L)) # 0.12247
dat
pv = rx2min(dat)
pv

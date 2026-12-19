joemn = function(k, dec, R0, C, N, y, d) {
  if (k == length(y)) {
    y[!is.na(R0)] = C
    yp <- exp(cns - sum(lgamma(y + 1)) - sum(lgamma(R - y + 
      1)))
    if (yp < mnp) {
      mny <<- y
      mnp <<- yp
    }
    return(0)
  }
  R00 <- R0
  C0 <- C
  N0 = N
  y0 = y
  if (d > 0) 
    R0[1:d] = NA
  rk <- which.max(R0)
  y[rk] = ifelse(dec, min(R0[rk], C), R0[rk] - min(R0[rk], 
    N - C))
  N = N - R0[rk]
  R0[rk] <- NA
  C <- C - y[rk]
  joemn(k + 1, 1, R0, C, N, y, d)
  if (!dec) 
    return(0)
  joemn(k, 0, R00, C0, N0, y, d)
  return(0)
}
joemx <- function(k, dec, x, C, N, y) {
  d = r - (k - 1)
  if (k == r) {
    y[r] <- C
    yp <- exp(cns - sum(lgamma(y + 1)) - sum(lgamma(R - y + 
      1)))
    if (mxp < yp) {
      mxy <<- y
      mxp <<- yp
    }
    return(0)
  }
  C0 <- C
  y0 <- y
  N0 <- N
  xup <- floor((R[k] + 1) * (C + d - 1)/(N + d))
  xlo <- ceiling(((R[k] + 1) * (C + 1)/(N + d)) - 1)
  if (C == 0) 
    xlo <- xup <- 0
  if (x > xup) 
    return(0)
  if (dec) 
    x <- xlo
  y[k] <- x
  C <- C - x
  N <- N - R[k]
  joemx(k + 1, 1, 0, C, N, y)
  joemx(k, 0, x + 1, C0, N0, y0)
  return(0)
}

trv <- function(k, dec, x, C, y, ppp, N, xc, inc) {
  if (k == r) {
    y[r] <- C
    p <- exp(cns - sum(lgamma(y + 1)) - sum(lgamma(R - y + 
      1)))
    if (p - obs > .Machine$double.eps^0.5) 
      pv <<- pv - p
    return(0)
  }
  C0 <- C
  y0 <- y
  N0 <- N
  ppp0 <- ppp
  xlo <- max(0, C - sum(R[(k + 1):r]))
  xup <- min(R[k], C)
  if (dec) 
    xc <- x <- mxy[k]
  if (x < xlo) 
    return(0)
  if (x > xup) {
    trv(k, 0, xc - 1, C0, y0, ppp0, N0, xc, -1)
    return(0)
  }
  y[k] <- x
  pp = dhyper(x, C, N - C, R[k])
  ppp = ppp * pp
  C <- C - x
  N = sum(R[(k + 1):r])
  if (r - k > 1) {
    mxp <<- 0
    joemx(k + 1, 1, 0, C, N, y)
    mnp <<- 1
    joemn(k + 1, 1, R, C, N, y, k)
    if (mnp - obs > tol) {
      pv <<- pv - ppp
      trv(k, 0, x + inc, C0, y0, ppp0, N0, xc, inc)
      return(0)
    }
    if (mxp - obs <= tol) {
      trv(k, 0, x + inc, C0, y0, ppp0, N0, xc, inc)
      return(0)
    }
  }
  trv(k + 1, 1, x + inc, C, y, ppp, N, xc, 1)
  trv(k, 0, x + inc, C0, y0, ppp0, N0, xc, inc)
  return(0)
}
rx2 <- function(dat) {
  pv <<- 1
  tol <<- .Machine$double.eps^0.5
  r <<- nrow(dat)
  R <<- apply(dat, 1, sum)
  C <- apply(dat, 2, sum)
  N <- sum(R)
  cns <<- sum(lgamma(R + 1)) + sum(lgamma(C + 1)) - lgamma(sum(dat) + 
    1)
  obs <<- exp(cns - sum(lgamma(dat + 1)))
  mxp <<- 0
  joemx(1, 1, 0, C[1], N, dat[, 1])
  trv(1, 1, mxy[1], C[1], dat[, 1], 1, N, xc, 1)
  return(pv)
}
cnt <<- 0
dat <- structure(c(0, 1, 3, 0, 2, 0, 1, 1), .Dim = c(4L, 2L))  #0.2571429
dat <- structure(c(2L, 0L, 1L, 2L, 0L, 1L, 2L, 1L), .Dim = c(4L, 2L)) # 0.5714

print(rx2(dat))



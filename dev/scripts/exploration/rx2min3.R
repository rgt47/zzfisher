trv <- function(k, dec, x, C, y, pv, xlo, xup, parent) {
	#print(dec)
  if (k == r) {
    y[r] <- C
    p <- exp(cns - sum(lgamma(y + 1))- sum(lgamma(R-y+1)))
    #print(p)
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
  #cat("decending.. \n")
  pv <- trv(k + 1, 1, 0, C, y, pv, xlo, xup,parent)
  #cat("returning... \n")
  #print(k)
  #print(xlo)
  #print(xup)
  pv <- trv(k, 0, x + 1, C0, y0, pv, xlo, xup,parent)
  return(pv)
}
rx2min <- function(dat) {
  r <<- nrow(dat)
  R <<- apply(dat, 1, sum)
  C <- apply(dat, 2, sum)
  lrr = lgamma(R+1)
  cns <<- sum(lgamma(R + 1)) + 
	  sum(lgamma(C + 1)) - lgamma(sum(dat) + 1)
  ltot = lgamma(sum(dat) + 1)
  foo = lgamma(dat+1)
  obs <<- exp(cns - sum(lgamma(dat + 1)))
  pv <- trv(1, 1, 0, C[1], dat[,1], 1, 0, R[1],parent)
  return(pv)
}
dat <- structure(c(2L, 0L, 1L, 2L, 0L, 1L, 2L, 1L), .Dim = c(4L, 2L)) # 0.5714
dat
pv = rx2min(dat)
pv

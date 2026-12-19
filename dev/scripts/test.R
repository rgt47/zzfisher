source('rx2.R')


dat0 <- structure(c(0, 0, 3, 0, 2, 1, 3, 1), .Dim = c(4L, 2L))
dat1 <- structure(c(2, 1, 1, 0, 2, 0, 2, 0, 1, 3), .Dim = c(5L, 2L))
dat2 <- structure(c(7, 7, 6, 0, 5, 3), .Dim = c(3L, 2L))
dat3 <- structure(c(2, 7, 6, 22, 17, 23), .Dim = c(3L, 2L))
dat4 <- structure(c(45, 20, 25, 5, 10, 5), .Dim = c(3L, 2L))
dat5 <-structure(c(0L, 2L, 0L, 3L, 1L, 0L, 2L, 0L), .Dim = c(4L, 2L))
dat6 <-structure(c(0L, 3L, 0L, 1L, 1L, 0L, 2L, 1L), .Dim = c(4L, 2L))
dat7 <-structure(c(0L, 0L, 1L, 4L, 1L, 1L, 1L, 0L), .Dim = c(4L, 2L))
dat8 <-structure(c(0L, 0L, 3L, 1L, 2L, 2L, 0L, 0L), .Dim = c(4L, 2L))
dat9 <-structure(c(0L, 1L, 0L, 0L, 1L, 2L, 1L, 1L), .Dim = c(4L, 2L))
dat10  <-structure(c(0L, 1L, 5L, 3L, 5L, 6L), .Dim = c(3L, 2L))
dat11 <- structure(c(7, 7, 6, 0, 5, 3), .Dim = c(3L, 2L))
dat12 <- structure(c(15, 12, 18, 19, 18, 5, 6, 5, 8, 2, 1, 2, 5, 4), .Dim = c(7L, 2L))
dat13 <- structure(c(5, 5, 4, 3, 8, 8, 8, 5, 5, 6, 7, 2, 2, 2), .Dim = c(7L, 2L))

pv0 = rx2(dat0)
ft0 = fisher.test(dat0)$p.value
pv1 = rx2(dat1)
ft1 = fisher.test(dat1)$p.value
pv2 = rx2(dat2)
ft2 = fisher.test(dat2)$p.value
pv3 = rx2(dat3)
ft3 = fisher.test(dat3)$p.value
pv4 = rx2(dat4)
ft4 = fisher.test(dat4)$p.value

pv5 = rx2(dat5)
ft5 = fisher.test(dat5)$p.value
pv6 = rx2(dat6)
ft6 = fisher.test(dat6)$p.value
pv7 = rx2(dat7)
ft7 = fisher.test(dat7)$p.value

pv8 = rx2(dat8)
ft8 = fisher.test(dat8)$p.value

pv9 = rx2(dat9)
ft9 = fisher.test(dat9)$p.value

pv10 = rx2(dat10)
ft10 = fisher.test(dat10)$p.value

pv11 = rx2(dat11)
ft11 = fisher.test(dat11)$p.value

pv12 = rx2(dat12)
ft12 = fisher.test(dat12)$p.value
pv13 = rx2(dat13)
ft13 = fisher.test(dat13)$p.value

if (abs(pv0 - ft0) > .001) {cat( '\n0 '); dput(dat0)}
if (abs(pv1 - ft1) > .001) {cat( '\n1 '); dput(dat1)}
if (abs(pv2 - ft2) > .001) {cat( '\n2 '); dput(dat2)}
if (abs(pv3 - ft3) > .001) {cat( '\n3 '); dput(dat3)}
if (abs(pv4 - ft4) > .001) {cat( '\n4 '); dput(dat4)}
if (abs(pv5 - ft5) > .001) {cat( '\n5 '); dput(dat5)}
if (abs(pv6 - ft6) > .001) {cat( '\n6 '); dput(dat6)}
if (abs(pv7 - ft7) > .001) {cat( '\n7 '); dput(dat7)}
if (abs(pv8 - ft8) > .001) {cat( '\n8 '); dput(dat8)}
if (abs(pv9 - ft9) > .001) {cat( '\n9 '); dput(dat9)}

if (abs(pv10 - ft10) > .001) {cat( '\n10 '); dput(dat10)}

if (abs(pv11 - ft11) > .001) {cat( '\n11 '); dput(dat11)}
if (abs(pv12 - ft12) > .001) {cat( '\n12 '); dput(dat12)}
if (abs(pv13 - ft13) > .001) {cat( '\n13 '); dput(dat13)}
options(digits=5)
options(warn=2)
runif(1:5)
#pr = c(1,2,3,4,5,6,7,8,9,10)
#pr = c(1,2,3,4,5,6)
set.seed(47)

for (i in 1:100)
{
  cat(i,' ')
kk <- sample(3:7,1)
pr = 1:(kk*2)
nn <- sample(10:100,1)
dat <- as.vector(rmultinom(1, nn, prob = pr))
dat <- matrix(dat, length(dat)/2, 2, byrow = T)
R <- apply(dat, 1, sum)
C <- apply(dat, 2, sum)
#if (!any(R==0) && !any(C==0)){
pv = rx2(dat)
#print(dat)
ft = fisher.test(dat)$p.value
#if ((pv5 - ft5) <= .01) cat(i, pv5, ft5, 'match\n')

if (abs(pv - ft) > .001) {cat( '\n'); dput(dat)}
#}

#}
}


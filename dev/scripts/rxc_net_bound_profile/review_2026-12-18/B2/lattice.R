suppressMessages(library(gmp))
f <- function(v) factorialZ(v)
cat('6! 1! == 5! 3!:', f(6) == f(5) * f(3), '\n')
cat('10! == 7! 6!:', f(10) == f(7) * f(6), '\n')
cat('16! == 14! 5! 2!:', f(16) == f(14) * f(5) * f(2), '\n')
## double log-weights of equal products, summed in table order
lf <- lfactorial(0:40)
cat('lf[10] - (lf[7] + lf[6]) =', lf[11] - (lf[8] + lf[7]), '\n')
cat('lf[16] - (lf[14] + lf[5] + lf[2]) =',
  lf[17] - (lf[15] + lf[6] + lf[3]), '\n')
## additive integer key: exponents of primes times fixed integers
pr <- c(2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
ex <- function(v) vapply(pr, function(p) {
  e <- 0; q <- p; while (q <= v) { e <- e + v %/% q; q <- q * p }; e }, 1)
Lp <- round(log(pr) * 2^40)
key <- function(v) sum(ex(v) * Lp)
cat('prime key 10! - (7! + 6!):', key(10) - key(7) - key(6), '\n')
naive <- function(v) round(lfactorial(v) * 2^40)
cat('rounded-log key 10! - (7! + 6!):', naive(10) - naive(7) - naive(6),
  '\n')
cat('rounded-log key 16! - (14! + 5! + 2!):',
  naive(16) - naive(14) - naive(5) - naive(2), '\n')
cat('max |key / 2^40 - log v!| for v <= 37:',
  max(abs(vapply(0:37, key, 1) / 2^40 - lfactorial(0:37))), '\n')
## Vandermonde over rows and the multinomial total (Fact 5)
r <- c(3, 4, 6); a <- 5
g <- expand.grid(0:r[1], 0:r[2], 0:r[3]); g <- g[rowSums(g) == a, ]
cat('sum prod C(r_i, y_i) - C(R, a) =',
  sum(choose(r[1], g[, 1]) * choose(r[2], g[, 2]) * choose(r[3], g[, 3])) -
    choose(sum(r), a), '\n')
## all 3 x 3 tables with rows rr, cols cc: sum of prod 1 / y! against
## n! / (prod r! prod c!)
rr <- c(3, 4, 5); cc <- c(2, 4, 6); tot <- 0
tabs <- list()
for (a1 in 0:3) for (a2 in 0:4) for (b1 in 0:3) for (b2 in 0:4) {
  y <- rbind(c(a1, b1, rr[1] - a1 - b1), c(a2, b2, rr[2] - a2 - b2), NA)
  y[3, ] <- cc - colSums(y[1:2, ])
  if (any(y < 0)) next
  tot <- tot + exp(-sum(lfactorial(y)))
  tabs[[length(tabs) + 1]] <- y
}
cat('multinomial total rel diff:', tot / exp(lfactorial(12) -
  sum(lfactorial(rr)) - sum(lfactorial(cc))) - 1, '\n')
## Proposition 1 mass: tables whose first column starts with y_1 = 1
sel <- vapply(tabs, function(y) y[1, 1] == 1, TRUE)
brute <- sum(vapply(tabs[sel], function(y) exp(-sum(lfactorial(y))), 1))
form <- exp(-lfactorial(1)) * choose(4 + 5, 2 - 1) /
  (factorial(4) * factorial(5)) / factorial(3 - 1) *
  factorial(12 - 2) / (factorial(4) * factorial(6))
cat('partial-fill mass rel diff:', brute / form - 1, '\n')

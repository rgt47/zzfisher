## Identity and validity checks for the B1 report.
source('<scratch>/review_B1/lib.R')
set.seed(20261218)

cat('--- A. Joe (1988) Example 2: R = (32,23,9), C = (32,19,13)\n')
R <- c(32, 23, 9); C <- c(32, 19, 13)
tabs <- list(); lw <- c()
for (a in 0:32) for (b in 0:19) for (d in 0:23) for (e in 0:19) {
  y <- matrix(c(a, d, C[1] - a - d, b, e, C[2] - b - e, R[1] - a - b,
    R[2] - d - e, 0), 3)
  y[3, 3] <- R[3] - y[3, 1] - y[3, 2]
  if (any(y < 0) || any(colSums(y) != C)) next
  tabs[[length(tabs) + 1L]] <- y; lw <- c(lw, sum(g(y)))
}
cat('tables:', length(tabs), '\n')
## local optimum under all single-unit 2 x 2 exchanges
loc2 <- function(y) {
  base <- sum(g(y))
  for (i in 1:3) for (i2 in 1:3) if (i != i2)
    for (j in 1:3) for (j2 in 1:3) if (j != j2) {
      z <- y; z[i, j] <- z[i, j] + 1; z[i2, j2] <- z[i2, j2] + 1
      z[i, j2] <- z[i, j2] - 1; z[i2, j] <- z[i2, j] - 1
      if (all(z >= 0) && sum(g(z)) > base + 1e-12) return(FALSE)
    }
  TRUE
}
ord <- order(lw, decreasing = TRUE)[1:200]
is_loc <- vapply(tabs[ord], loc2, TRUE)
cat('2 x 2-exchange local optima among the 200 most probable:',
  sum(is_loc), '\n')
for (i in ord[is_loc]) {
  cat('  ratio to the maximum:', format(exp(lw[i] - max(lw)), digits = 10),
    ' table:', paste(t(tabs[[i]]), collapse = ' '), '\n')
}
cat('252/250 =', 252 / 250, '\n')

cat('--- B. Upper bounds: validity and tightness, 3 and 4 columns\n')
res <- list()
for (rep in 1:300) {
  m <- sample(3:4, 1); k <- sample(3:4, 1)
  n <- sample(12:30, 1)
  kind <- sample(c('balanced', 'unequal'), 1)
  pc <- if (kind == 'balanced') rep(1, k) else 2^(seq_len(k) - 1)
  cols <- sort(as.vector(rmultinom(1, n, pc))); if (any(cols == 0)) next
  r <- sort(as.vector(rmultinom(1, n, rep(1, m))))
  e <- ext(r, cols); ub <- up_bounds(r, cols)
  lam_r <- rnorm(k)
  ur <- up_bounds(r, cols, lam_r)['lagr']
  stopifnot(ub >= e[1] - 1e-9, ur >= e[1] - 1e-9)
  ## best multipliers by a general optimizer (the dual is convex)
  f <- function(l) up_bounds(r, cols, l)['lagr']
  o <- optim(-log(cols), f, method = 'Nelder-Mead',
    control = list(maxit = 2000, reltol = 1e-13))
  stopifnot(o$value >= e[1] - 1e-9)
  lb <- lo_bounds(r, cols)
  stopifnot(lb[c('lo_a', 'lo_b')] <= e[2] + 1e-9,
    is.na(lb['merge']) || lb['merge'] <= e[2] + 1e-9)
  res[[length(res) + 1L]] <- data.frame(kind, m, k, n,
    gap_cur = ub['cur'] - e[1], gap_b = ub['up_b'] - e[1],
    gap_lagr = ub['lagr'] - e[1], gap_opt = o$value - e[1],
    gap_min = min(ub['cur'], ub['lagr']) - e[1],
    lgap_cur = e[2] - lb['cur'], lgap_merge = e[2] - lb['merge'],
    range = e[1] - e[2])
}
res <- do.call(rbind, res)
cat('cases:', nrow(res), ' (all bounds valid)\n')
agg <- function(d) round(c(n = nrow(d), sapply(d[, c('gap_cur', 'gap_b',
  'gap_lagr', 'gap_min', 'gap_opt', 'lgap_cur', 'lgap_merge', 'range')],
  median, na.rm = TRUE)), 3)
print(rbind(balanced = agg(res[res$kind == 'balanced', ]),
  unequal = agg(res[res$kind == 'unequal', ])))
cat('share with gap exactly 0 (below 1e-9): cur',
  mean(res$gap_cur < 1e-9), ' lagr', mean(res$gap_lagr < 1e-9),
  ' optimized multipliers', mean(res$gap_opt < 1e-6), '\n')
cat('largest gap with optimized multipliers:', max(res$gap_opt), '\n')

cat('--- C. E_k concave; G_i(b) valid, never above U, exact at k = 2\n')
for (k in 2:5) {
  d <- diff(es(0:60, k)); stopifnot(diff(d) <= 1e-12)
}
## G(b) = max sum_l [g(y_l) + E_{k-1}(s_l - y_l)], sum y = b
G_brute <- function(s, b, k) {
  f <- fills(s, b)
  max(apply(f, 1, function(y) sum(g(y) + es(s - y, k - 1))))
}
G_greedy <- function(s, b, k) {
  y <- integer(length(s)); tot <- sum(es(s, k - 1))
  for (u in seq_len(b)) {
    gain <- ifelse(y < s, g(y + 1) - g(y) + es(s - y - 1, k - 1) -
      es(s - y, k - 1), -Inf)
    i <- which.max(gain); tot <- tot + gain[i]; y[i] <- y[i] + 1L
  }
  tot
}
gg <- list()
for (rep in 1:300) {
  m <- sample(2:4, 1); k <- sample(2:4, 1)
  s <- sort(sample(1:12, m, replace = TRUE)); b <- sample(0:sum(s), 1)
  gb <- G_brute(s, b, k); gr <- G_greedy(s, b, k)
  stopifnot(abs(gb - gr) < 1e-9, gb <= sum(es(s, k)) + 1e-9)
  if (k == 2) stopifnot(abs(gb - two_col(s, b)$hi[1, b + 1]) < 1e-9)
  gg[[length(gg) + 1L]] <- data.frame(k, share = b / sum(s),
    slack = sum(es(s, k)) - gb)
}
gg <- do.call(rbind, gg)
cat('greedy = brute force in', nrow(gg), 'cases; G <= sum E_k always\n')
gg$dist <- cut(abs(gg$share - 1 / gg$k), c(-1, 0.05, 0.15, 0.3, 1))
print(aggregate(slack ~ dist, gg[gg$k > 2, ], function(x)
  round(c(n = length(x), median = median(x), max = max(x)), 3)))

cat('--- D. Fast backward pass for the two-column finish\n')
## max: H_k = h_k (+) H_{k+1} is a max-plus convolution of concave
## sequences, so its increments are the merged increments.
## min: a concave sum is smallest at a vertex, where at most one row
## is strictly inside (0, r_i); rows at 0 or r_i all weigh -log r_i!.
fast_two_col <- function(r, a) {
  m <- length(r); sf <- c(rev(cumsum(rev(r))), 0)
  hi <- matrix(-Inf, m + 1, a + 1); lo <- matrix(Inf, m + 1, a + 1)
  hi[m + 1, 1] <- lo[m + 1, 1] <- 0
  sub <- matrix(FALSE, m + 2, a + 1)   # sub[k, b+1]: b is a subset sum of r[k..m]
  sub[m + 1, 1] <- TRUE
  slopes <- numeric(0); base <- 0
  for (k in m:1) {
    y <- 0:r[k]; h <- g(y) + g(r[k] - y)
    slopes <- sort(c(slopes, diff(h)), decreasing = TRUE)
    base <- base + h[1]
    Hfull <- base + c(0, cumsum(slopes))        # all b in 0..sf[k]
    bs <- 0:min(a, sf[k])
    hi[k, bs + 1] <- Hfull[bs + 1]
    for (b in bs) {
      sub[k, b + 1] <- sub[k + 1, b + 1] ||
        (b >= r[k] && sub[k + 1, b - r[k] + 1])
      v <- Inf
      v <- min(v, g(r[k]) + lo[k + 1, b + 1])
      if (b >= r[k]) v <- min(v, g(r[k]) + lo[k + 1, b - r[k] + 1])
      ## row k strictly inside: the other rows take a subset sum
      ys <- max(0, b - sf[k + 1]):min(r[k], b)
      ok <- ys[sub[k + 1, b - ys + 1]]
      if (length(ok)) {
        rest <- if (k < m) sum(g(r[(k + 1):m])) else 0
        ## h_k is smallest nearest the ends of 0..r_k
        cand <- c(min(ok), max(ok))
        v <- min(v, min(g(cand) + g(r[k] - cand)) + rest)
      }
      lo[k, b + 1] <- v
    }
  }
  list(hi = hi, lo = lo)
}
nchk <- 0
for (rep in 1:400) {
  m <- sample(2:6, 1); r <- sort(sample(1:10, m, replace = TRUE))
  a <- sample(1:(sum(r) - 1), 1)
  s <- two_col(r, a); f <- fast_two_col(r, a)
  ok <- is.finite(s$hi)
  stopifnot(max(abs(s$hi[ok] - f$hi[ok])) < 1e-9,
    max(abs(s$lo[ok] - f$lo[ok])) < 1e-9)
  nchk <- nchk + sum(ok)
}
cat('fast pass equals the plain pass on', nchk, 'cells of 400 states\n')

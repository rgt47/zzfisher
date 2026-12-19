## Shared helpers for the B1 checks. Scratch only.
lf <- function(x) lgamma(x + 1)
g <- function(y) -lf(y)
TOL <- 3.45254e-7

es <- function(v, k) {
  b <- v %/% k; e <- v %% k
  -((k - e) * lf(b) + e * lf(b + 1))
}

## max of sum g(y_t), sum y = total, 0 <= y_t <= caps_t
water_fill <- function(total, caps) {
  caps <- sort(caps); q <- length(caps); v <- 0; rem <- total
  for (t in seq_len(q)) {
    left <- q - t + 1; level <- rem %/% left
    if (caps[t] <= level) {
      v <- v - lf(caps[t]); rem <- rem - caps[t]
    } else {
      extra <- rem %% left
      return(v - (left - extra) * lf(level) - extra * lf(level + 1))
    }
  }
  if (rem == 0) v else -Inf
}

## max of sum log(y_t!), same constraints (fill largest caps first)
concentrate <- function(total, caps) {
  caps <- sort(caps, decreasing = TRUE); v <- 0; rem <- total
  for (cp in caps) {
    take <- min(cp, rem); v <- v + lf(take); rem <- rem - take
    if (rem == 0) break
  }
  v
}

## Two columns: exact max and min of sum_i h_i(y_i), sum y = a,
## h_i(y) = g(y) + g(r_i - y), by the plain backward pass.
two_col <- function(r, a) {
  m <- length(r); sf <- c(rev(cumsum(rev(r))), 0)
  hi <- matrix(-Inf, m + 1, a + 1); lo <- matrix(Inf, m + 1, a + 1)
  hi[m + 1, 1] <- lo[m + 1, 1] <- 0
  for (k in m:1) for (b in 0:min(a, sf[k])) {
    y0 <- max(0, b - sf[k + 1]); y1 <- min(r[k], b)
    if (y0 > y1) next
    ys <- y0:y1
    h <- g(ys) + g(r[k] - ys)
    hi[k, b + 1] <- max(h + hi[k + 1, b - ys + 1])
    lo[k, b + 1] <- min(h + lo[k + 1, b - ys + 1])
  }
  list(hi = hi, lo = lo)
}

## All fills of a column: integer vectors y with 0 <= y <= r, sum = a.
fills <- function(r, a) {
  m <- length(r)
  if (m == 1) return(if (a <= r) matrix(a, 1, 1) else matrix(0L, 0, 1))
  sf <- sum(r[-1])
  out <- list()
  for (v in max(0, a - sf):min(r[1], a)) {
    sub <- fills(r[-1], a - v)
    if (nrow(sub)) out[[length(out) + 1L]] <- cbind(v, sub)
  }
  if (length(out)) do.call(rbind, out) else matrix(0L, 0, m)
}

## Exact max and min of the log-weight over all tables with rows r
## and columns cols (brute force over column fills, memoized on the
## sorted residual rows).
ext_memo <- new.env()
ext <- function(r, cols) {
  r <- sort(r)
  if (length(cols) == 1) return(c(sum(g(r)), sum(g(r))))
  key <- paste(c(r, 0, cols), collapse = ',')
  hit <- ext_memo[[key]]
  if (!is.null(hit)) return(hit)
  if (length(cols) == 2) {
    tc <- two_col(r, cols[1])
    res <- c(tc$hi[1, cols[1] + 1], tc$lo[1, cols[1] + 1])
  } else {
    f <- fills(r, cols[1])
    best <- -Inf; worst <- Inf
    for (i in seq_len(nrow(f))) {
      e <- ext(r - f[i, ], cols[-1]); w <- sum(g(f[i, ]))
      best <- max(best, w + e[1]); worst <- min(worst, w + e[2])
    }
    res <- c(best, worst)
  }
  ext_memo[[key]] <- res
  res
}

## Row-decomposed Lagrangian table: psi[v + 1] = max over splits of v
## into the columns `caps` (entries capped by them) of
## sum_j [g(y_j) - lam_j y_j]. Greedy is exact: each term is concave.
psi_table <- function(vmax, lam, caps) {
  k <- length(lam); y <- integer(k); out <- numeric(vmax + 1); cur <- 0
  for (v in seq_len(vmax)) {
    gain <- ifelse(y < caps, -log(y + 1) - lam, -Inf)
    j <- which.max(gain)
    if (!is.finite(gain[j])) { out[(v + 1):(vmax + 1)] <- -Inf; break }
    cur <- cur + gain[j]; y[j] <- y[j] + 1L; out[v + 1] <- cur
  }
  out
}

## Upper bounds on the max log-weight for rows r, columns cols.
up_bounds <- function(r, cols, lam = -log(cols)) {
  k <- length(cols)
  up_b <- sum(es(r, k))
  up_a <- sum(vapply(cols, water_fill, 0, caps = r))
  psi <- psi_table(max(r), lam, cols)
  up_l <- sum(lam * cols) + sum(psi[r + 1])
  c(up_a = up_a, up_b = up_b, cur = min(up_a, up_b), lagr = up_l)
}

lo_bounds <- function(r, cols) {
  lo_a <- -sum(vapply(cols, concentrate, 0, caps = r))
  lo_b <- -sum(vapply(r, concentrate, 0, caps = cols))
  mg <- NA_real_
  if (length(cols) == 3) {
    mg <- max(vapply(1:3, function(j) {
      a <- cols[j]
      two_col(sort(r), a)$lo[1, a + 1]
    }, 0))
  }
  c(lo_a = lo_a, lo_b = lo_b, cur = max(lo_a, lo_b), merge = mg)
}

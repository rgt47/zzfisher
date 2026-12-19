## Decision counts at the root column fill under different bounds.
## One class (q = 0) at the root; fills are enumerated without the
## symmetry reduction. Scratch only.
source('<scratch>/review_B1/lib.R')

greedy_G <- function(s, b, tab) {
  ## max sum_l [g(y_l) + tab[s_l - y_l + 1]], sum y = b
  y <- integer(length(s)); tot <- sum(tab[s + 1])
  for (u in seq_len(b)) {
    gain <- ifelse(y < s, -log(y + 1) + tab[pmax(s - y, 1)] - tab[s - y + 1],
      -Inf)
    i <- which.max(gain); tot <- tot + gain[i]; y[i] <- y[i] + 1L
  }
  tot
}

run_table <- function(obs) {
  if (nrow(obs) > ncol(obs)) obs <- t(obs)
  s <- sort(rowSums(obs)); cols <- sort(colSums(obs))
  m <- length(s); k <- length(cols); vmax <- max(s)
  room <- log1p(TOL) - sum(lf(obs))
  lam <- -log(cols)
  es_k <- es(0:vmax, k); es_k1 <- es(0:vmax, k - 1)
  psi_k <- psi_table(vmax, lam, rep(Inf, k))
  psi_k1 <- psi_table(vmax, lam[-1], rep(Inf, k - 1))
  const1 <- sum(lam[-1] * cols[-1])
  cm_k <- -vapply(0:vmax, concentrate, 0, caps = cols)
  cm_k1 <- -vapply(0:vmax, concentrate, 0, caps = cols[-1])

  ## exact extremes of every node, by full enumeration
  ex <- new.env()
  build <- function(i, y, b) {
    if (i == m + 1) {
      if (b != 0) return(NULL)
      e <- ext(s - y, cols[-1])
    } else {
      e <- c(-Inf, Inf)
      for (v in max(0, b - sum(s[-(1:i)])):min(s[i], b)) {
        ch <- build(i + 1, c(y, v), b - v)
        if (is.null(ch)) next
        e <- c(max(e[1], g(v) + ch[1]), min(e[2], g(v) + ch[2]))
      }
      if (!is.finite(e[1])) return(NULL)
    }
    ex[[paste(c(i, y), collapse = ',')]] <- e
    e
  }
  build(1, integer(), cols[1])

  upper <- function(kind, i, y, b) {
    pl <- seq_len(i - 1); un <- if (i <= m) i:m else integer()
    res <- s[pl] - y
    switch(kind,
      V0 = sum(es_k1[res + 1]) + sum(es_k[s[un] + 1]),
      V1 = sum(es_k1[res + 1]) + greedy_G(s[un], b, es_k1),
      V2 = const1 + sum(psi_k1[res + 1]) + lam[1] * b +
        sum(psi_k[s[un] + 1]),
      V3 = const1 + sum(psi_k1[res + 1]) + greedy_G(s[un], b, psi_k1),
      V4 = min(upper('V1', i, y, b), upper('V3', i, y, b)),
      EX = ex[[paste(c(i, y), collapse = ',')]][1])
  }
  lower <- function(kind, i, y, b) {
    pl <- seq_len(i - 1); un <- if (i <= m) i:m else integer()
    switch(kind, none = -Inf,
      D1 = sum(cm_k1[s[pl] - y + 1]) + sum(cm_k[s[un] + 1]),
      DX = ex[[paste(c(i, y), collapse = ',')]][2])
  }
  walk <- function(uk, lk) {
    calls <- 0; passed <- 0; settled <- 0; dropped <- 0
    rec <- function(i, y, b, w) {
      calls <<- calls + 1
      if (i > 1 || i == m + 1) {
        if (w + upper(uk, i, y, b) <= room) {
          settled <<- settled + 1; return(invisible())
        }
        if (w + lower(lk, i, y, b) > room) {
          dropped <<- dropped + 1; return(invisible())
        }
      }
      if (i == m + 1) { passed <<- passed + 1; return(invisible()) }
      for (v in max(0, b - sum(s[-(1:i)])):min(s[i], b))
        rec(i + 1, c(y, v), b - v, w + g(v))
    }
    rec(1, integer(), cols[1], 0)
    c(calls = calls, passed = passed, settled = settled, dropped = dropped)
  }
  ## every node: each upper variant >= exact max, D1 <= exact min
  nchk <- 0
  val <- function(i, y, b) {
    if (i > 1) {
      e <- ex[[paste(c(i, y), collapse = ',')]]
      for (v in c('V0', 'V1', 'V2', 'V3'))
        stopifnot(upper(v, i, y, b) >= e[1] - 1e-9)
      stopifnot(lower('D1', i, y, b) <= e[2] + 1e-9)
      nchk <<- nchk + 1
    }
    if (i == m + 1) return(invisible())
    for (v in max(0, b - sum(s[-(1:i)])):min(s[i], b))
      val(i + 1, c(y, v), b - v)
  }
  val(1, integer(), cols[1])
  NODES_CHECKED <<- NODES_CHECKED + nchk
  ## complete fills: carried under the child's stored bounds
  f <- fills(s, cols[1])
  car <- c(cur = 0, lagr = 0, exact = 0, hi_only = 0, lo_only = 0)
  side <- c(in_S = 0, out = 0, mixed = 0)
  for (r in seq_len(nrow(f))) {
    ch <- sort(s - f[r, ]); w <- sum(g(f[r, ])); e <- ext(ch, cols[-1])
    if (k - 1 == 2) { hi <- e[1]; hl <- e[1] } else {
      ub <- up_bounds(ch, cols[-1]); hi <- ub['cur']
      hl <- min(ub['cur'], ub['lagr'])
    }
    lo <- lo_bounds(ch, cols[-1])['cur']
    und <- function(h, l) !(w + h <= room) && !(w + l > room)
    car <- car + c(und(hi, lo), und(hl, lo), und(e[1], e[2]),
      und(e[1], lo), und(hi, e[2]))
    side <- side + c(w + e[1] <= room, w + e[2] > room, und(e[1], e[2]))
  }
  variants <- list(c('V0', 'none'), c('V1', 'none'), c('V2', 'none'),
    c('V3', 'none'), c('V4', 'none'), c('EX', 'none'), c('V0', 'D1'),
    c('V0', 'DX'), c('EX', 'DX'))
  out <- t(vapply(variants, function(v) walk(v[1], v[2]), numeric(4)))
  rownames(out) <- vapply(variants, paste, '', collapse = '+')
  list(walk = out, carried = car, side = side, fills = nrow(f),
    p = fisher.test(obs)$p.value)
}

gen <- function(kind, m, k, n) {
  repeat {
    if (kind == 'assoc') {
      pr <- matrix(1, m, k); for (i in 1:m) pr[i, i] <- 9
      x <- matrix(rmultinom(1, n, pr), m, k)
    } else {
      pc <- if (kind == 'balanced') rep(1, k) else 2^(seq_len(k) - 1)
      cc <- as.vector(rmultinom(1, n, pc))
      rr <- as.vector(rmultinom(1, n, rep(1, m)))
      if (any(cc == 0) || any(rr == 0)) next
      x <- r2dtable(1, rr, cc)[[1]]
    }
    if (all(rowSums(x) > 0) && all(colSums(x) > 0)) return(x)
  }
}

NODES_CHECKED <- 0
set.seed(20261218)
shapes <- list(c(3, 3, 36), c(3, 4, 32), c(4, 4, 24))
rows <- list()
for (sh in shapes) for (kind in c('balanced', 'unequal', 'assoc')) {
  acc <- NULL; car <- 0; side <- 0; fl <- 0; ps <- c()
  for (rep in 1:8) {
    r <- run_table(gen(kind, sh[1], sh[2], sh[3]))
    acc <- if (is.null(acc)) r$walk else acc + r$walk
    car <- car + r$carried; side <- side + r$side; fl <- fl + r$fills
    ps <- c(ps, r$p)
  }
  cat(sprintf('\n=== %d x %d, n = %d, %s; 8 tables; median p = %.2g; complete fills %d\n',
    sh[1], sh[2], sh[3], kind, median(ps), fl))
  print(acc)
  cat('complete fills by exact side (in S / outside / mixed):', side, '\n')
  cat('complete fills carried: current', car['cur'], ' +lagr', car['lagr'],
    ' exact', car['exact'], ' exact hi only', car['hi_only'],
    ' exact lo only', car['lo_only'], '\n')
}

cat('\nnodes at which all partial-fill bounds were checked against the exact extremes:', NODES_CHECKED, '\n')

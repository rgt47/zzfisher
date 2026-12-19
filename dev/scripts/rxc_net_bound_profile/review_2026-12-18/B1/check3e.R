## Mirror of the network pass (all layers above the two-column finish)
## with class lists, counting work under four bound variants:
##   base : even-split settle test (as in src/rxc_net_bound2.cpp)
##   lagr : settle test and child upper bound also use the
##          column-weighted table (multipliers -log c_j)
##   drop : base plus a drop test from the per-row concentrate table
##   both : lagr plus drop
## Fills are enumerated without the symmetry reduction; no p-value is
## computed, only decisions. Scratch only.
source('<scratch>/review_B1/lib.R')

mirror <- function(obs, use_lagr, use_drop, max_calls = 6e4, child = 'cur') {
  if (nrow(obs) > ncol(obs)) obs <- t(obs)
  s0 <- sort(rowSums(obs)); cols <- sort(colSums(obs))
  m <- length(s0); nc <- length(cols); vmax <- max(s0)
  room <- log1p(TOL) - sum(lf(obs))
  calls <- 0; settled <- 0; dropped <- 0; built <- 0; carried <- 0
  looked <- 0
  cur <- new.env()
  cur[[paste(s0, collapse = ',')]] <- list(s = s0, q = 0)
  for (col in seq_len(nc - 2)) {
    k <- nc - col + 1; rc <- cols[col:nc]; lam <- -log(rc)
    es_k <- es(0:vmax, k); es_k1 <- es(0:vmax, k - 1)
    psi_k <- psi_table(vmax, lam, rep(Inf, k))
    psi_k1 <- psi_table(vmax, lam[-1], rep(Inf, k - 1))
    const1 <- sum(lam[-1] * rc[-1])
    cm_k <- -vapply(0:vmax, concentrate, 0, caps = rc)
    cm_k1 <- -vapply(0:vmax, concentrate, 0, caps = rc[-1])
    nxt <- new.env(); fut <- new.env()
    for (key in ls(cur)) {
      st <- cur[[key]]; s <- st$s; q <- st$q
      qmax <- max(q); qmin <- min(q)
      suf <- c(rev(cumsum(rev(s))), 0)
      suf_es <- c(rev(cumsum(rev(es_k[s + 1]))), 0)
      suf_psi <- c(rev(cumsum(rev(psi_k[s + 1]))), 0)
      suf_cm <- c(rev(cumsum(rev(cm_k[s + 1]))), 0)
      rec <- function(i, y, b, w, u0, u2, l1) {
        calls <<- calls + 1
        if (calls > max_calls) stop('too many calls')
        if (i > 1) {
          up <- u0 + suf_es[i]
          if (use_lagr) up <- min(up, const1 + u2 + lam[1] * b + suf_psi[i])
          if (qmax + w + up <= room) {
            settled <<- settled + 1; return(invisible())
          }
          if (use_drop && qmin + w + l1 + suf_cm[i] > room) {
            dropped <<- dropped + 1; return(invisible())
          }
        }
        if (i == m + 1) {
          ch <- sort(s - y); ck <- paste(ch, collapse = ',')
          looked <<- looked + 1
          f <- fut[[ck]]
          if (is.null(f)) {
            built <<- built + 1
            if (k - 1 == 2) {
              hi <- two_col(ch, rc[2])$hi[1, rc[2] + 1]
            } else {
              ub <- up_bounds(ch, rc[-1])
              hi <- if (use_lagr) min(ub['cur'], ub['lagr']) else ub['cur']
            }
            lb <- lo_bounds(ch, rc[-1]); lo <- lb['cur']
            if (k - 1 == 2 && child != 'cur')
              lo <- two_col(ch, rc[2])$lo[1, rc[2] + 1]
            if (k - 1 == 3 && child == 'merge') lo <- max(lo, lb['merge'])
            if (k - 1 > 2 && child == 'exact') {
              e <- ext(ch, rc[-1]); hi <- e[1]; lo <- e[2]
            }
            f <- c(hi, lo)
            fut[[ck]] <- f
          }
          keep <- q[q > room - w - f[1] & q <= room - w - f[2]]
          if (length(keep)) {
            carried <<- carried + length(keep)
            old <- nxt[[ck]]
            nq <- unique(round(c(old$q, keep + w), 9))
            nxt[[ck]] <- list(s = ch, q = nq)
          }
          return(invisible())
        }
        for (v in max(0, b - suf[i + 1]):min(s[i], b))
          rec(i + 1, c(y, v), b - v, w + g(v), u0 + es_k1[s[i] - v + 1],
            u2 + psi_k1[s[i] - v + 1], l1 + cm_k1[s[i] - v + 1])
      }
      rec(1, integer(), rc[1], 0, 0, 0, 0)
    }
    cur <- nxt
  }
  fin_states <- length(ls(cur))
  fin_classes <- sum(vapply(ls(cur), function(z) length(cur[[z]]$q), 0))
  c(calls = calls, settled = settled, dropped = dropped, looked = looked,
    built = built, carried = carried, fin_states = fin_states,
    fin_classes = fin_classes)
}

gen <- function(kind, m, k, n, th = 9) {
  repeat {
    if (kind == 'assoc') {
      pr <- matrix(1, m, k); for (i in 1:m) pr[i, i] <- th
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

run_set <- function(label, tabs) {
  tot <- NULL; t0 <- proc.time()[3]; ps <- c(); done <- 0
  for (x in tabs) {
    r <- tryCatch(rbind(
      base = mirror(x, FALSE, FALSE),
      lo2 = mirror(x, FALSE, FALSE, child = 'lo2'),
      merge = mirror(x, FALSE, FALSE, child = 'merge'),
      exact = mirror(x, FALSE, FALSE, child = 'exact'),
      exact_drop = mirror(x, TRUE, TRUE, child = 'exact')),
      error = function(e) NULL)
    if (is.null(r)) next
    tot <- if (is.null(tot)) r else tot + r
    done <- done + 1
    ps <- c(ps, fisher.test(x, workspace = 2e7)$p.value)
    if (proc.time()[3] - t0 > 6) break
  }
  cat(sprintf('\n=== %s: %d tables, p from %.1e to %.1e (median %.1e)\n',
    label, done, min(ps), max(ps), median(ps)))
  print(tot)
  cat('ratio to base:\n')
  print(round(sweep(tot, 2, tot['base', ], '/'), 2))
}

set.seed(20261218)
args <- commandArgs(TRUE)
which_set <- if (length(args)) args[1] else 'synthetic'
if (which_set == 'synthetic') {
  for (sh in list(c(3, 4, 40), c(4, 4, 32), c(3, 5, 30)))
    for (kind in c('balanced', 'unequal', 'assoc'))
      run_set(sprintf('%d x %d, n = %d, %s', sh[1], sh[2], sh[3], kind),
        lapply(1:4, function(i) gen(kind, sh[1], sh[2], sh[3])))
} else {
  real <- list(
    mammograms = matrix(c(34, 10, 2, 0, 6, 8, 8, 2, 2, 5, 4, 12,
      0, 1, 2, 14), 4, byrow = TRUE),
    sexfun = matrix(c(7, 7, 2, 3, 2, 8, 3, 7, 1, 5, 4, 9,
      2, 8, 9, 14), 4, byrow = TRUE),
    pathologist = matrix(c(22, 2, 2, 0, 0, 5, 7, 14, 0, 0,
      0, 2, 36, 0, 0, 0, 1, 14, 7, 0, 0, 0, 3, 0, 3), 5, byrow = TRUE))
  for (nm in names(real)) run_set(nm, real[nm])
}

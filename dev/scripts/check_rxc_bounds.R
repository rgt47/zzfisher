## Brute-force comparison of completion bounds for the m x c tree
## (src/rxc_tree_memo.cpp), against the exact completion extrema.
##
## The reference set of each margin pair is enumerated in full, so the
## exact maximum and minimum completion log-probability of every node
## of the column-major cell-by-cell tree are known. Candidate bounds:
##
##   upper (skip a subtree lying wholly in S):
##     B0   the kernel's mixed bound: capped water-filling on the
##          current column, uncapped balanced split on later columns
##     U1   Lagrangian row prices, lambda_i = log(row residual),
##          capped greedy per column
##     U2   two-column reduction: current column against the merged
##          later columns, exact greedy over rows
##     U12  min(B0, U1, U2)
##   lower (add a subtree lying wholly in U in one step):
##     L0   the kernel's concentration bound
##     L1   Lagrangian row prices, exact per-column DP, best of
##          lambda = 0, +log(residual), -log(residual)
##
## For several observed tables per reference set, the script counts
## the nodes a tree visits when it skips by each upper bound (and,
## separately, also adds U-subtrees by each lower bound), against the
## exact ideal and against the unpruned tree.
##
## Run from the repository root:
##   Rscript analysis/scripts/check_rxc_bounds.R

suppressPackageStartupMessages(library(data.table))
set.seed(20261121L)
tau <- 3.45254e-7

source_lines <- readLines('analysis/scripts/check_interval_property.R')
eval(parse(text = source_lines[seq_len(grep('^shapes <- list',
  source_lines) - 1L)]))

lfv <- lfactorial(0:400)
lf <- function(v) lfv[v + 1L]

balanced <- function(s, k) {
  q <- s %/% k
  rho <- s %% k
  -((k - rho) * lf(q) + rho * lf(q + 1L))
}

top_sum <- function(inc, total) {
  if (total == 0L) return(0)
  if (length(inc) < total) return(-Inf)
  sum(sort(inc, decreasing = TRUE)[seq_len(total)])
}

greedy_col <- function(caps, total, lam) {
  inc <- unlist(lapply(seq_along(caps), function(a)
    if (caps[a] > 0L) -log(seq_len(caps[a])) + lam[a] else NULL))
  top_sum(inc, total)
}

conc_col <- function(caps, total) {
  o <- order(caps, decreasing = TRUE)
  rem <- total
  v <- 0
  for (a in o) {
    y <- min(caps[a], rem)
    v <- v - lf(y)
    rem <- rem - y
  }
  if (rem > 0L) Inf else v
}

dp_min_col <- function(caps, total, lam) {
  best <- c(0, rep(Inf, total))
  for (a in seq_along(caps)) {
    nb <- rep(Inf, total + 1L)
    for (s in 0:total) {
      if (!is.finite(best[s + 1L])) next
      y <- 0:min(caps[a], total - s)
      v <- best[s + 1L] - lf(y) + lam[a] * y
      nb[s + y + 1L] <- pmin(nb[s + y + 1L], v)
    }
    best <- nb
  }
  best[total + 1L]
}

node_bounds <- function(tab, k, m, c, r, cc) {
  Y <- matrix(tab, m, c, byrow = TRUE)
  j <- k %/% (m - 1L) + 1L
  i <- k %% (m - 1L) + 1L
  placed <- matrix(FALSE, m, c)
  if (j > 1L) placed[, seq_len(j - 1L)] <- TRUE
  if (i > 1L) placed[seq_len(i - 1L), j] <- TRUE
  placed_lp <- -sum(lf(Y[placed]))
  rres <- r - rowSums(Y * placed)
  cres_j <- cc[j] - sum(Y[placed[, j], j])
  open <- i:m
  later <- if (j < c) (j + 1L):c else integer(0)
  nl <- length(later)
  b0 <- greedy_col(rres[open], cres_j, rep(0, length(open))) +
    sum(vapply(later, function(h) balanced(cc[h], m), 0))
  lam <- ifelse(rres > 0L, log(pmax(rres, 1L)), 0)
  u1 <- greedy_col(rres[open], cres_j, lam[open]) +
    sum(vapply(later, function(h) greedy_col(rres, cc[h], lam), 0)) -
    sum(lam * rres)
  closed <- setdiff(seq_len(m), open)
  const2 <- sum(vapply(closed, function(a) balanced(rres[a], nl), 0))
  h_inc <- unlist(lapply(open, function(a) {
    t <- seq_len(min(rres[a], cres_j))
    if (!length(t)) return(NULL)
    h <- -lf(t) + balanced(rres[a] - t, nl)
    h0 <- balanced(rres[a], nl)
    diff(c(h0, h))
  }))
  base2 <- sum(vapply(open, function(a) balanced(rres[a], nl), 0))
  u2 <- const2 + base2 + top_sum(h_inc, cres_j)
  l0 <- conc_col(rres[open], cres_j) +
    sum(vapply(later, function(h) conc_col(rres, cc[h]), 0))
  l1 <- max(vapply(list(0 * lam, lam, -lam), function(L)
    dp_min_col(rres[open], cres_j, L[open]) +
      sum(vapply(later, function(h) dp_min_col(rres, cc[h], L), 0)) -
      sum(L * rres), 0))
  c(placed_lp + c(b0, u1, u2, l0, l1))
}

shapes <- list(
  list(m = 3, c = 3, n = c(15, 24, 36, 45)),
  list(m = 3, c = 4, n = c(14, 20, 26)),
  list(m = 4, c = 3, n = c(14, 20, 26)),
  list(m = 4, c = 4, n = c(12, 16)),
  list(m = 3, c = 5, n = c(12, 16)),
  list(m = 5, c = 3, n = c(12, 16)))
reps <- 2L
max_tables <- 8000L

summ <- list()
for (sh in shapes) for (n in sh$n) for (rep in seq_len(reps)) {
  m <- sh$m; c <- sh$c
  mg <- random_margins(m, c, n)
  if (any(mg$r == 0L) || any(mg$c == 0L)) next
  tabs <- enumerate_tables(mg$r, mg$c)
  if (nrow(tabs) > max_tables) next
  lc <- sum(lfactorial(mg$r)) + sum(lfactorial(mg$c)) - lfactorial(n)
  lp <- log_prob(tabs, mg$r, mg$c)
  fi <- free_index(m, c, 'column')
  d <- length(fi)
  X <- tabs[, fi, drop = FALSE]
  nodes <- list()
  for (k in 0:d) {
    key <- if (k == 0L) rep('', nrow(X)) else
      do.call(paste, c(as.data.frame(X[, seq_len(k), drop = FALSE]),
        sep = ','))
    pkey <- if (k == 0L) rep(NA_character_, nrow(X)) else if (k == 1L)
      rep('', nrow(X)) else
      do.call(paste, c(as.data.frame(X[, seq_len(k - 1L), drop = FALSE]),
        sep = ','))
    dt <- data.table(nk = key, pkey = pkey, lp = lp,
      row = seq_len(nrow(X)))
    g <- dt[, .(pkey = pkey[1], emax = max(lp), emin = min(lp),
      row = row[1]), by = nk]
    g[, depth := k]
    if (k < d) {
      b <- t(vapply(g$row, function(z)
        node_bounds(tabs[z, ], k, m, c, mg$r, mg$c), numeric(5)))
      b <- b + lc
    } else {
      b <- cbind(g$emax, g$emax, g$emax, g$emin, g$emin)
    }
    g[, c('B0', 'U1', 'U2', 'L0', 'L1') := as.data.table(b)]
    nodes[[k + 1L]] <- g
  }
  nd <- rbindlist(nodes)
  nd[, U12 := pmin(B0, U1, U2)]
  bad <- nd[, sum(B0 < emax - 1e-9) + sum(U1 < emax - 1e-9) +
    sum(U2 < emax - 1e-9) + sum(L0 > emin + 1e-9) +
    sum(L1 > emin + 1e-9)]
  if (bad > 0L) stop('invalid bound at ', m, 'x', c, ' n=', n)
  obs <- unique(c(sample.int(nrow(tabs), 2L),
    sample.int(nrow(tabs), 2L, prob = exp(lp))))
  for (o in obs) {
    th <- lp[o] + log1p(tau)
    p <- sum(exp(lp[lp <= th]))
    visit <- function(ub, lb) {
      vis <- nd[depth == 0L, nk]
      total <- 1L
      for (k in 0:(d - 1L)) {
        cur <- nd[depth == k & nk %in% vis]
        expd <- cur[get(ub) > th]
        if (!is.null(lb)) expd <- expd[!(get(lb) > th)]
        vis <- expd$nk
        ch <- nd[depth == k + 1L & pkey %in% vis]
        total <- total + nrow(ch)
        vis <- ch$nk
      }
      total
    }
    res <- data.table(m = m, c = c, n = n, n_tables = nrow(tabs),
      nodes_all = nrow(nd), p = p,
      exact_S = visit('emax', NULL), B0_S = visit('B0', NULL),
      U1_S = visit('U1', NULL), U2_S = visit('U2', NULL),
      U12_S = visit('U12', NULL),
      exact_SU = visit('emax', 'emin'), B0L0 = visit('B0', 'L0'),
      U12L1 = visit('U12', 'L1'))
    summ[[length(summ) + 1L]] <- res
  }
  cat(sprintf('%dx%d n=%d tables=%d nodes=%d done\n', m, c, n,
    nrow(tabs), nrow(nd)))
}
summ <- rbindlist(summ)
out_dir <- file.path('analysis', 'data', 'derived_data')
fwrite(summ, file.path(out_dir, 'rxc_bounds_check.csv'))

cat('\nAll bounds valid at every node (checked against exact extrema).\n')
cat('Nodes visited, summed over observed tables, by shape:\n')
print(summ[, .(obs = .N, all = sum(nodes_all), exact_S = sum(exact_S),
  B0 = sum(B0_S), U1 = sum(U1_S), U2 = sum(U2_S), U12 = sum(U12_S),
  exact_SU = sum(exact_SU), B0L0 = sum(B0L0), U12L1 = sum(U12L1)),
  by = .(m, c)])
cat('\nGap closed toward exact (S side): (B0 - X) / (B0 - exact)\n')
print(summ[, .(U1 = round(sum(B0_S - U1_S) / sum(B0_S - exact_S), 3),
  U2 = round(sum(B0_S - U2_S) / sum(B0_S - exact_S), 3),
  U12 = round(sum(B0_S - U12_S) / sum(B0_S - exact_S), 3),
  SU_gap_closed = round(sum(B0L0 - U12L1) / sum(B0L0 - exact_SU), 3)),
  by = .(m, c)])

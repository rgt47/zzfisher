## Brute-force check of claims R4 and R8 of
## docs/rxc_convex_region_plan_2026-11-21.md.
##
## R4: at every node of a cell-by-cell enumeration of an m x c
## reference set, the exact maximum completion log-probability is a
## concave function of the value x placed at the next free cell. The
## weaker property the interval rule needs is that it is unimodal in
## x (its super-level sets are intervals).
##
## R8: the number of tables more probable than the observed one is
## close to the lattice-point count of an ellipsoid built from the
## multivariate hypergeometric covariance.
##
## Every table of each reference set is enumerated, so all maxima
## are exact. Run from the repository root:
##   Rscript analysis/scripts/check_interval_property.R

suppressPackageStartupMessages(library(data.table))
set.seed(20261121L)

tau <- 3.45254e-7
tol <- 1e-9

compositions <- function(total, caps) {
  k <- length(caps)
  if (k == 1L) {
    if (total <= caps[1]) return(matrix(total, 1L, 1L))
    return(matrix(integer(0), 0L, 1L))
  }
  rest_cap <- sum(caps[-1])
  lo <- max(0L, total - rest_cap)
  hi <- min(caps[1], total)
  if (lo > hi) return(matrix(integer(0), 0L, k))
  do.call(rbind, lapply(lo:hi, function(v) {
    sub <- compositions(total - v, caps[-1])
    if (nrow(sub) == 0L) return(NULL)
    cbind(v, sub)
  }))
}

enumerate_tables <- function(r, cc) {
  m <- length(r)
  rows <- list(list(cells = integer(0), res = cc))
  for (i in seq_len(m - 1L)) {
    nxt <- list()
    for (s in rows) {
      comp <- compositions(r[i], s$res)
      for (k in seq_len(nrow(comp))) {
        nxt[[length(nxt) + 1L]] <- list(
          cells = c(s$cells, comp[k, ]), res = s$res - comp[k, ])
      }
    }
    rows <- nxt
  }
  full <- t(vapply(rows, function(s) c(s$cells, s$res),
    numeric((m) * length(cc))))
  full
}

log_prob <- function(tabs, r, cc) {
  n <- sum(r)
  sum(lfactorial(r)) + sum(lfactorial(cc)) - lfactorial(n) -
    rowSums(lfactorial(tabs))
}

free_index <- function(m, c, order) {
  g <- expand.grid(j = seq_len(c - 1L), i = seq_len(m - 1L))
  idx <- (g$i - 1L) * c + g$j
  if (order == 'column') {
    g2 <- expand.grid(i = seq_len(m - 1L), j = seq_len(c - 1L))
    idx <- (g2$i - 1L) * c + g2$j
  }
  idx
}

check_order <- function(tabs, lp, m, c, order) {
  fi <- free_index(m, c, order)
  X <- tabs[, fi, drop = FALSE]
  d <- length(fi)
  out <- list(nodes = 0L, concave_viol = 0L, unimodal_viol = 0L,
    gap_viol = 0L, worst_second_diff = -Inf)
  for (k in seq_len(d) - 1L) {
    dt <- data.table(X[, seq_len(k + 1L), drop = FALSE], lp = lp)
    setnames(dt, c(paste0('p', seq_len(k + 1L)), 'lp'))
    pre <- if (k == 0L) character(0) else paste0('p', seq_len(k))
    xcol <- paste0('p', k + 1L)
    g <- dt[, .(g = max(lp)), by = c(pre, xcol)]
    setorderv(g, c(pre, xcol))
    res <- g[, {
      x <- get(xcol)
      gap <- any(diff(x) != 1L)
      sd2 <- if (length(g) >= 3L) diff(g, differences = 2L) else
        numeric(0)
      worst <- if (length(sd2)) max(sd2) else -Inf
      dg <- sign(round(diff(g), 12))
      dg <- dg[dg != 0]
      unimodal <- !any(diff(dg) > 0)
      list(gap = gap, worst = worst, unimodal = unimodal)
    }, by = pre]
    out$nodes <- out$nodes + nrow(res)
    out$gap_viol <- out$gap_viol + sum(res$gap)
    out$concave_viol <- out$concave_viol + sum(res$worst > tol)
    out$unimodal_viol <- out$unimodal_viol + sum(!res$unimodal)
    out$worst_second_diff <- max(out$worst_second_diff, res$worst)
  }
  out
}

hyper_cov <- function(r, cc, m, c) {
  n <- sum(r)
  g <- expand.grid(j = seq_len(c - 1L), i = seq_len(m - 1L))
  d <- nrow(g)
  S <- matrix(0, d, d)
  for (a in seq_len(d)) for (b in seq_len(d)) {
    i <- g$i[a]; j <- g$j[a]; k <- g$i[b]; l <- g$j[b]
    S[a, b] <- r[i] * cc[j] * (n * (i == k) - r[k]) *
      (n * (j == l) - cc[l]) / (n^2 * (n - 1))
  }
  S
}

ellipsoid_count <- function(q, S) {
  d <- nrow(S)
  pi^(d / 2) / gamma(d / 2 + 1) * q^(d / 2) * sqrt(det(S))
}

random_margins <- function(m, c, n) {
  rr <- as.integer(table(factor(sample.int(m, n, TRUE), 1:m)))
  cc <- as.integer(table(factor(sample.int(c, n, TRUE), 1:c)))
  list(r = rr, c = cc)
}

shapes <- list(
  list(m = 3, c = 3, n = c(9, 15, 24, 36)),
  list(m = 3, c = 4, n = c(10, 16, 22)),
  list(m = 4, c = 3, n = c(10, 16, 22)),
  list(m = 4, c = 4, n = c(10, 14)),
  list(m = 3, c = 5, n = c(10, 14)),
  list(m = 5, c = 3, n = c(10, 14)),
  list(m = 2, c = 5, n = c(12, 20)))
reps <- 3L
max_tables <- 3e5

r4 <- list()
r8 <- list()
for (sh in shapes) for (n in sh$n) for (rep in seq_len(reps)) {
  mg <- random_margins(sh$m, sh$c, n)
  if (any(mg$r == 0L) || any(mg$c == 0L)) next
  tabs <- enumerate_tables(mg$r, mg$c)
  if (nrow(tabs) > max_tables) next
  lp <- log_prob(tabs, mg$r, mg$c)
  stopifnot(abs(sum(exp(lp)) - 1) < 1e-9)
  for (ord in c('row', 'column')) {
    ck <- check_order(tabs, lp, sh$m, sh$c, ord)
    r4[[length(r4) + 1L]] <- data.table(m = sh$m, c = sh$c, n = n,
      rows = paste(mg$r, collapse = ','),
      cols = paste(mg$c, collapse = ','), order = ord,
      n_tables = nrow(tabs), nodes = ck$nodes,
      gap_viol = ck$gap_viol, concave_viol = ck$concave_viol,
      unimodal_viol = ck$unimodal_viol,
      worst_second_diff = ck$worst_second_diff)
  }
  S <- hyper_cov(mg$r, mg$c, sh$m, sh$c)
  d <- (sh$m - 1L) * (sh$c - 1L)
  lmode <- max(lp)
  obs <- unique(c(sample.int(nrow(tabs), 3L),
    sample.int(nrow(tabs), 3L, prob = exp(lp))))
  for (o in obs) {
    thr <- lp[o] + log1p(tau)
    n_u <- sum(lp > thr)
    p <- sum(exp(lp[lp <= thr]))
    q_mode <- 2 * (lmode - lp[o])
    q_chi <- qchisq(max(1 - p, 1e-300), d)
    r8[[length(r8) + 1L]] <- data.table(m = sh$m, c = sh$c, n = n,
      d = d, n_tables = nrow(tabs), p = p, n_U = n_u,
      frac_U = n_u / nrow(tabs),
      pred_mode = ellipsoid_count(q_mode, S),
      pred_chisq = ellipsoid_count(q_chi, S))
  }
}
r4 <- rbindlist(r4)
r8 <- rbindlist(r8)

out_dir <- file.path('analysis', 'data', 'derived_data')
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
fwrite(r4, file.path(out_dir, 'interval_property_check.csv'))
fwrite(r8, file.path(out_dir, 'convex_region_size_check.csv'))

cat('R4: reference sets checked:', nrow(r4) / 2, ' node checks:',
  sum(r4$nodes), '\n')
print(r4[, .(sets = .N, nodes = sum(nodes), gap = sum(gap_viol),
  concave = sum(concave_viol), unimodal = sum(unimodal_viol),
  worst = max(worst_second_diff)), by = .(m, c, order)])
cat('\nR8: observed tables:', nrow(r8), '\n')
r8[, ratio_mode := n_U / pred_mode]
r8[, ratio_chisq := n_U / pred_chisq]
print(r8[n_U >= 20, .(obs = .N,
  med_frac_U = median(frac_U),
  med_ratio_mode = median(ratio_mode),
  iqr_mode = paste(round(quantile(ratio_mode, c(.25, .75)), 2),
    collapse = '-'),
  med_ratio_chisq = median(ratio_chisq)), by = .(m, c, d)])

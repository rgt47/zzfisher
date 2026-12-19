## Is the child bound concave in the value x placed at the next cell?
## The sibling cutoff of src/rxc_tree_memo.cpp needs it. Checked for
## the kernel's bound (B0, control), the Lagrangian bound (U1), the
## two-column reduction (U2) and their minimum (U12), on enumerated
## reference sets, column-major cell order. Helpers come from
## check_rxc_bounds.R.
##
## Run from the repository root:
##   Rscript analysis/scripts/check_u2_concavity.R

src <- readLines('analysis/scripts/check_rxc_bounds.R')
eval(parse(text = src[seq_len(grep('^shapes <- list', src) - 1L)]))

tol <- 1e-9
shapes <- list(
  list(m = 3, c = 3, n = c(15, 24, 36, 45)),
  list(m = 3, c = 4, n = c(14, 20, 26)),
  list(m = 4, c = 3, n = c(14, 20, 26)),
  list(m = 4, c = 4, n = c(12, 16)),
  list(m = 3, c = 5, n = c(12, 16)),
  list(m = 5, c = 3, n = c(12, 16)))
reps <- 2L
max_tables <- 8000L

shape_of <- function(v) {
  if (length(v) < 3L) return(c(concave = TRUE, unimodal = TRUE))
  sd2 <- diff(v, differences = 2L)
  dg <- sign(round(diff(v), 12))
  dg <- dg[dg != 0]
  c(concave = all(sd2 <= tol), unimodal = !any(diff(dg) > 0))
}

out <- list()
worst <- list()
for (sh in shapes) for (n in sh$n) for (rep in seq_len(reps)) {
  m <- sh$m; c <- sh$c
  mg <- random_margins(m, c, n)
  if (any(mg$r == 0L) || any(mg$c == 0L)) next
  tabs <- enumerate_tables(mg$r, mg$c)
  if (nrow(tabs) > max_tables) next
  lp <- log_prob(tabs, mg$r, mg$c)
  fi <- free_index(m, c, 'column')
  d <- length(fi)
  X <- tabs[, fi, drop = FALSE]
  for (k in 1:d) {
    pkey <- if (k == 1L) rep('', nrow(X)) else
      do.call(paste, c(as.data.frame(X[, seq_len(k - 1L), drop = FALSE]),
        sep = ','))
    dt <- data.table(pkey = pkey, x = X[, k], lp = lp,
      row = seq_len(nrow(X)))
    g <- dt[, .(emax = max(lp), row = row[1]), by = .(pkey, x)]
    if (k < d) {
      b <- t(vapply(g$row, function(z)
        node_bounds(tabs[z, ], k, m, c, mg$r, mg$c), numeric(5)))
      g[, `:=`(B0 = b[, 1], U1 = b[, 2], U2 = b[, 3])]
    } else {
      g[, `:=`(B0 = emax, U1 = emax, U2 = emax)]
    }
    g[, U12 := pmin(B0, U1, U2)]
    setorder(g, pkey, x)
    res <- g[, {
      s0 <- shape_of(B0); s1 <- shape_of(U1)
      s2 <- shape_of(U2); s12 <- shape_of(U12)
      list(nchild = .N,
        B0_cc = s0[1], B0_um = s0[2], U1_cc = s1[1], U1_um = s1[2],
        U2_cc = s2[1], U2_um = s2[2], U12_cc = s12[1], U12_um = s12[2],
        U2_worst = if (.N >= 3L) max(diff(U2, differences = 2L)) else
          -Inf)
    }, by = pkey]
    res[, `:=`(m = m, c = c, n = n, depth = k - 1L,
      col_boundary = ((k - 1L) %% (m - 1L)) == 0L)]
    out[[length(out) + 1L]] <- res
  }
  cat(sprintf('%dx%d n=%d tables=%d done\n', m, c, n, nrow(tabs)))
}
res <- rbindlist(out)
fwrite(res, file.path('analysis', 'data', 'derived_data',
  'u2_concavity_check.csv'))

multi <- res[nchild >= 3L]
cat('\nNodes with at least three children:', nrow(multi), '\n')
cat('Violations (count of nodes), by shape:\n')
print(multi[, .(nodes = .N,
  B0_nonconcave = sum(!B0_cc), B0_nonunimodal = sum(!B0_um),
  U1_nonconcave = sum(!U1_cc), U1_nonunimodal = sum(!U1_um),
  U2_nonconcave = sum(!U2_cc), U2_nonunimodal = sum(!U2_um),
  U12_nonconcave = sum(!U12_cc), U12_nonunimodal = sum(!U12_um),
  U2_worst = round(max(U2_worst), 4)), by = .(m, c)])
cat('\nU2 violations by position of the next cell:\n')
print(multi[, .(nodes = .N, U2_nonconcave = sum(!U2_cc),
  U2_nonunimodal = sum(!U2_um)), by = .(col_boundary)])

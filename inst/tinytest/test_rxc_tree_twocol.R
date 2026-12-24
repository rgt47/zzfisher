library(tinytest)

# Tests for the second-generation m x c tree kernel .rxc_tree_twocol_cpp
# (src/rxc_tree_twocol.cpp).
#
#
# Three references:
#   - complete enumeration, summed in log space (exact, for small p);
#   - the frozen first-generation kernel .rxc_tree_walk_cpp, which
#     computes the same sum by the same tree and must agree closely;
#   - fisher.test, whose FEXACT merges paths within a tolerance, so
#     it gets a looser bound.

dp <- zzfisher:::.rxc_tree_twocol_cpp
memo <- zzfisher:::.rxc_tree_walk_cpp
as_int <- function(x) { storage.mode(x) <- 'integer'; x }

.lse <- function(x) {
  if (!length(x)) return(-Inf)
  mx <- max(x)
  if (!is.finite(mx)) return(mx)
  mx + log(sum(exp(x - mx)))
}

# Log P of every table with the margins of dat.
.enum_logp <- function(dat) {
  r <- rowSums(dat)
  cs <- colSums(dat)
  m <- nrow(dat)
  lconst <- sum(lfactorial(r)) + sum(lfactorial(cs)) - lfactorial(sum(dat))
  out <- numeric(0)
  comps <- function(tot, cap) {
    if (length(cap) == 1L) {
      return(if (tot <= cap) matrix(tot, 1L) else matrix(0L, 0L, 1L))
    }
    res <- list()
    for (v in 0:min(tot, cap[1])) {
      sub <- comps(tot - v, cap[-1])
      if (nrow(sub)) res[[length(res) + 1L]] <- cbind(v, sub)
    }
    if (!length(res)) return(matrix(0L, 0L, length(cap)))
    do.call(rbind, res)
  }
  rec <- function(i, cap, acc) {
    if (i == m) {
      out <<- c(out, acc - sum(lfactorial(cap)))
      return(invisible())
    }
    cc <- comps(r[i], cap)
    for (j in seq_len(nrow(cc))) {
      rec(i + 1L, cap - cc[j, ], acc - sum(lfactorial(cc[j, ])))
    }
  }
  rec(1L, cs, 0)
  lconst + out
}

.oracle_p <- function(dat, tol = 3.45254e-7) {
  lp <- .enum_logp(dat)
  lobs <- sum(lfactorial(rowSums(dat))) + sum(lfactorial(colSums(dat))) -
    lfactorial(sum(dat)) - sum(lfactorial(dat))
  min(1, exp(.lse(lp[lp <= lobs + log1p(tol)])))
}

rel <- function(a, b) abs(a - b) / b

# Edge cases of the last-column path: a zero row margin, a zero
# column total, a zero residual row on entering the last column,
# m = 2 (generic path), c = 2 (the last column is the whole table),
# p = 1, and small p.
edge <- list(
  zero_row_4x3   = matrix(c(3, 0, 2, 4, 1, 0, 5, 2, 0, 0, 3, 1), 4),
  zero_col_3x4   = matrix(c(2, 3, 1, 0, 0, 0, 4, 1, 2, 1, 2, 3), 3),
  zero_resid_4x3 = matrix(c(5, 0, 0, 0, 0, 2, 3, 1, 0, 1, 2, 4), 4),
  m2_2x5         = matrix(c(3, 0, 1, 4, 2, 2, 0, 5, 4, 1), 2),
  c2_5x2         = matrix(c(4, 1, 3, 0, 6, 2, 5, 1, 4, 0), 5),
  c2_3x2         = matrix(c(20, 0, 0, 0, 20, 20), 3),
  p_one_3x3      = matrix(c(1, 1, 1, 1, 1, 1, 1, 1, 1), 3),
  diag8_3x3      = diag(8, 3),
  diag12_3x3     = diag(12, 3),
  moderate_4x4   = matrix(c(2, 0, 1, 3, 1, 2, 0, 1, 0, 3, 2, 0, 1, 1, 0, 2), 4)
)
for (nm in names(edge)) {
  d <- as_int(edge[[nm]])
  ref <- .oracle_p(d)
  got <- dp(d)
  expect_true(is.finite(got) && rel(got, ref) < 1e-12,
              info = sprintf('dp vs enumeration on %s: got %.17g, oracle %.17g',
                             nm, got, ref))
  expect_true(rel(got, memo(d)) < 1e-10,
              info = sprintf('dp vs frozen kernel on %s', nm))
}

# Random tables, including m = 2 and c = 2, against the frozen kernel
# and fisher.test.
set.seed(20261122)
n_checked <- 0L
for (k in 1:150) {
  m <- sample(2:5, 1)
  cc <- sample(2:5, 1)
  n <- sample(5:24, 1)
  r <- as.integer(rmultinom(1, n, rep(1, m)))
  cm <- as.integer(rmultinom(1, n, rep(1, cc)))
  d <- r2dtable(1, r, cm)[[1]]
  got <- dp(d)
  # The frozen kernel adds table masses one at a time in plain double
  # precision and drifts by up to about 1e-12 here (case 41: 1.2e-12
  # from the exact rational value, against 6.6e-15 for dp, which uses
  # compensated summation). Its gate is therefore looser.
  expect_true(rel(got, memo(d)) < 1e-10,
              info = sprintf('dp vs frozen kernel, random %dx%d n=%d (case %d)',
                             m, cc, n, k))
  # 600 larger tables gave at most 2.5e-13 (plan, Section 8.5).
  expect_true(rel(got, fisher.test(d)$p.value) < 1e-11,
              info = sprintf('dp vs fisher.test, random %dx%d n=%d (case %d)',
                             m, cc, n, k))
  n_checked <- n_checked + 1L
}
expect_equal(n_checked, 150L, info = 'all random cases ran')

# Tied residual rows in the last free column are enumerated once per
# pair with a multiplicity, and the table is reoriented and reordered
# on entry. Tables built with many equal row margins (pairs, a triple,
# zero-residual ties) and wide tables that are transposed, against
# enumeration.
tied <- list(
  pairs_4x3   = matrix(c(2, 1, 3, 0, 1, 2, 0, 3, 2, 2, 2, 2), 4),
  triple_4x4  = matrix(c(1, 2, 0, 3, 2, 1, 2, 0, 1, 1, 2, 1,
                         1, 1, 1, 1), 4),
  all_eq_5x3  = matrix(c(2, 1, 0, 1, 2, 1, 1, 2, 2, 0, 0, 1, 1, 0,
                         1), 5),
  ones_6x3    = matrix(c(1, 0, 0, 1, 0, 1, 0, 1, 0, 0, 1, 0, 0, 0,
                         1, 0, 0, 0), 6),
  wide_2x7    = matrix(c(3, 0, 1, 2, 0, 3, 2, 1, 1, 1, 0, 2, 4, 0), 2),
  wide_3x6    = matrix(c(2, 0, 1, 1, 2, 0, 0, 1, 2, 3, 0, 1, 1, 1, 1,
                         0, 2, 2), 3)
)
for (nm in names(tied)) {
  d <- as_int(tied[[nm]])
  ref <- .oracle_p(d)
  expect_true(rel(dp(d), ref) < 1e-12,
              info = sprintf('dp vs enumeration on tied/wide %s', nm))
}

# The p-value does not depend on the orientation or on the order of
# rows and columns; the kernel must return it for every presentation.
set.seed(20261123)
for (k in 1:40) {
  m <- sample(2:5, 1)
  cc <- sample(2:6, 1)
  n <- sample(8:30, 1)
  r <- as.integer(rmultinom(1, n, rep(1, m)))
  cm <- as.integer(rmultinom(1, n, rep(1, cc)))
  d <- r2dtable(1, r, cm)[[1]]
  p0 <- dp(d)
  pr <- dp(d[sample(m), sample(cc), drop = FALSE])
  pt <- dp(t(d))
  expect_true(rel(pr, p0) < 1e-12 && rel(pt, p0) < 1e-12,
              info = sprintf('dp invariant to order and transpose, case %d', k))
}

# Input checks are inherited from the first-generation kernel.
expect_error(dp(matrix(1L, 1, 3)), info = 'one row is rejected')
expect_error(dp(matrix(-1L, 2, 2)), info = 'negative entries are rejected')

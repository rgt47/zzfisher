library(tinytest)

# Tests for the exact conditional likelihood ratio (G^2) test,
# net_g2_cpp() and its kernel .rxc_net_g2_cpp (src/rxc_net_g2.cpp).
#
# References:
#   - complete enumeration in R of every table with the observed
#     margins, ordering by T = sum x log x (equivalent to G^2 when the
#     margins are fixed), tail T >= T_obs - 1e-7;
#   - SAS PROC FREQ EXACT LRCHI p-values and G^2 values, run on SAS
#     OnDemand for Academics on 2026-11-27 (SAS prints 14 digits);
#   - fisher.test, for the kernel's stat = 'fisher' mode, which must
#     reproduce Fisher's test.
#
# The kernel is reached through the namespace of the exported
# function, so this file does not name the package.

kern <- get('.rxc_net_g2_cpp', envir = environment(net_g2_cpp))
as_int <- function(x) { storage.mode(x) <- 'integer'; x }
rel <- function(a, b) abs(a - b) / max(b, 1e-300)

# Exact p-value by listing every table with the margins of dat.
.enum_g2 <- function(dat) {
  f <- function(v) ifelse(v > 1, v * log(v), 0)
  r <- rowSums(dat)
  cs <- colSums(dat)
  m <- nrow(dat)
  k <- ncol(dat)
  lconst <- sum(lfactorial(r)) + sum(lfactorial(cs)) - lfactorial(sum(dat))
  t_obs <- sum(f(dat))
  p <- 0
  col_fill <- function(j, res, t, lp) {
    if (j == k) {
      t <- t + sum(f(res))
      lp <- lp - sum(lfactorial(res))
      if (t >= t_obs - 1e-7) p <<- p + exp(lconst + lp)
      return(invisible())
    }
    cell <- function(i, left, res, t, lp) {
      if (i > m) {
        if (left == 0) col_fill(j + 1, res, t, lp)
        return(invisible())
      }
      for (v in 0:min(res[i], left)) {
        res2 <- res
        res2[i] <- res[i] - v
        cell(i + 1, left - v, res2, t + f(v), lp - lfactorial(v))
      }
    }
    cell(1, cs[j], res, t, lp)
  }
  col_fill(1, r, 0, 0)
  min(p, 1)
}

g2_of <- function(x) {
  e <- outer(rowSums(x), colSums(x)) / sum(x)
  pos <- x > 0
  2 * sum(x[pos] * log(x[pos] / e[pos]))
}

# SAS EXACT LRCHI, from analysis/data/derived_data/g2_prototype/
# (sas_lrchi.csv, sas_tables_long.csv; the 3 x 3 table from
# check_g2.R). mp1 to mp5 are problems of Mehta and Patel (1983).
sas <- list(
  t3x3 = list(x = matrix(c(2, 0, 3, 1, 4, 0, 0, 1, 5), 3, byrow = TRUE),
              p = 0.00890775890776, g2 = NA),
  mp1 = list(x = matrix(c(1, 4, 1, 4, 1, 4, 0, 4, 0, 4, 0, 4, 1, 4, 3, 1,
                          3, 1), 2),
             p = 0.07440729621894, g2 = 15.9733523140762),
  mp2 = list(x = matrix(c(2, 1, 1, 1, 0, 3, 0, 2, 1, 1, 3, 1, 2, 1, 1, 2,
                          6, 1, 0, 0), 4),
             p = 0.15269837719917, g2 = 21.0523156825826),
  mp3 = list(x = matrix(c(2, 1, 1, 1, 0, 3, 0, 2, 1, 1, 3, 1, 2, 1, 1, 2,
                          6, 1, 0, 0, 5, 2, 0, 0), 4),
             p = 0.07680214899077, g2 = 27.1103034566271),
  mp5 = list(x = matrix(c(1, 2, 0, 1, 0, 2, 0, 1, 1, 1, 2, 0, 1, 2, 1,
                          1, 2, 1, 0, 1, 1, 3, 2, 0, 1, 0, 0, 7, 0, 0), 5),
             p = 0.05180858164274, g2 = 34.6927993378151)
)
for (nm in names(sas)) {
  s <- sas[[nm]]
  res <- net_g2_cpp(s$x)
  expect_true(rel(res$p.value, s$p) < 1e-10,
              info = sprintf('p agrees with SAS on %s: %.15g vs %.15g', nm,
                             res$p.value, s$p))
  if (!is.na(s$g2)) {
    expect_true(rel(unname(res$statistic), s$g2) < 1e-12,
                info = sprintf('G2 agrees with SAS on %s', nm))
  }
}

# Edge cases: 2 x 2, two columns, zero rows and columns, the
# proportional table (G^2 = 0, p = 1), a single nonzero row (p = 1),
# wide tables that are transposed inside, and ties among margins.
edge <- list(
  t2x2       = matrix(c(3, 1, 1, 3), 2),
  t2x2_skew  = matrix(c(7, 0, 2, 5), 2),
  c2_5x2     = matrix(c(4, 1, 3, 0, 6, 2, 5, 1, 4, 0), 5),
  zero_row   = matrix(c(3, 0, 2, 4, 1, 0, 5, 2, 0, 0, 3, 1), 4),
  zero_col   = matrix(c(2, 3, 1, 0, 0, 0, 4, 1, 2, 1, 2, 3), 3),
  propor_3x3 = matrix(2, 3, 3),
  wide_2x7   = matrix(c(3, 0, 1, 2, 0, 3, 2, 1, 1, 1, 0, 2, 4, 0), 2),
  tied_4x3   = matrix(c(2, 1, 3, 0, 1, 2, 0, 3, 2, 2, 2, 2), 4),
  diag_3x3   = diag(5, 3)
)
for (nm in names(edge)) {
  d <- as_int(edge[[nm]])
  ref <- .enum_g2(d)
  got <- net_g2_cpp(d)$p.value
  expect_true(rel(got, ref) < 1e-12,
              info = sprintf('net_g2_cpp vs enumeration on %s: %.17g vs %.17g',
                             nm, got, ref))
}
expect_equal(net_g2_cpp(matrix(2L, 3, 3))$p.value, 1,
             info = 'proportional table gives p = 1')
expect_equal(net_g2_cpp(matrix(c(1L, 0L, 2L, 0L), 2))$p.value, 1,
             info = 'a single nonzero row gives p = 1')
# Worked by hand: margins (4, 4) x (4, 4), observed a = 3; the tables
# a = 0, 1, 3, 4 have G^2 at least the observed value, with weights
# 1, 16, 16, 1 out of choose(8, 4) = 70.
expect_true(rel(net_g2_cpp(matrix(c(3L, 1L, 1L, 3L), 2))$p.value,
                34 / 70) < 1e-14,
            info = '2 x 2 table against a hand calculation')

# Random tables against enumeration, for every setting of the three
# switches that turn off the version 5 devices (exact two-column
# bounds, two-column finish, group settling).
settings <- expand.grid(exact2 = c(TRUE, FALSE), finish = c(TRUE, FALSE),
                        group = c(TRUE, FALSE))
set.seed(20261127)
n_checked <- 0L
for (k in 1:40) {
  m <- sample(2:4, 1)
  cc <- sample(2:5, 1)
  n <- sample(6:16, 1)
  r <- as.integer(rmultinom(1, n, rep(1, m)))
  cm <- as.integer(rmultinom(1, n, rep(1, cc)))
  d <- r2dtable(1, r, cm)[[1]]
  ref <- .enum_g2(d)
  for (s in seq_len(nrow(settings))) {
    got <- kern(d, 'g2', settings$exact2[s], settings$finish[s],
                settings$group[s])
    expect_true(rel(got, ref) < 1e-12,
                info = sprintf('kernel vs enumeration, %dx%d n=%d case %d, setting %d',
                               m, cc, n, k, s))
  }
  n_checked <- n_checked + 1L
}
expect_equal(n_checked, 40L, info = 'all random cases ran')

# stat = 'fisher' must reproduce Fisher's test.
set.seed(20261128)
for (k in 1:40) {
  m <- sample(2:5, 1)
  cc <- sample(2:5, 1)
  n <- sample(8:30, 1)
  r <- as.integer(rmultinom(1, n, rep(1, m)))
  cm <- as.integer(rmultinom(1, n, rep(1, cc)))
  d <- r2dtable(1, r, cm)[[1]]
  expect_true(rel(kern(d, 'fisher'), fisher.test(d)$p.value) < 1e-11,
              info = sprintf('fisher mode vs fisher.test, %dx%d n=%d case %d',
                             m, cc, n, k))
}

# The p-value does not depend on orientation or on the order of rows
# and columns.
set.seed(20261129)
for (k in 1:30) {
  m <- sample(2:5, 1)
  cc <- sample(2:6, 1)
  n <- sample(8:30, 1)
  r <- as.integer(rmultinom(1, n, rep(1, m)))
  cm <- as.integer(rmultinom(1, n, rep(1, cc)))
  d <- r2dtable(1, r, cm)[[1]]
  p0 <- kern(d)
  pr <- kern(d[sample(m), sample(cc), drop = FALSE])
  pt <- kern(t(d))
  expect_true(rel(pr, p0) < 1e-12 && rel(pt, p0) < 1e-12,
              info = sprintf('invariant to order and transpose, case %d', k))
}

# The htest object.
h <- net_g2_cpp(sas$mp2$x)
expect_inherits(h, 'htest')
expect_true(grepl('Likelihood Ratio', h$method), info = 'method label')
expect_equal(names(h$statistic), 'G2')
expect_true(abs(unname(h$statistic) - g2_of(sas$mp2$x)) < 1e-12,
            info = 'statistic is G^2')

# Input checks.
expect_error(net_g2_cpp(matrix(1L, 1, 3)), info = 'one row is rejected')
expect_error(net_g2_cpp(matrix(-1L, 2, 2)), info = 'negative counts rejected')
expect_error(net_g2_cpp(matrix(1.5, 2, 2)), info = 'fractions rejected')
expect_error(net_g2_cpp(array(1L, c(2, 2, 2))), info = '3D arrays rejected')
expect_error(kern(as_int(diag(300, 9))), pattern = 'too large',
             info = 'state keys that do not fit 64 bits stop cleanly')
expect_error(kern(as_int(diag(2, 3)), 'x2'), info = 'unknown stat rejected')

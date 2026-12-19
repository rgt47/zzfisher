library(tinytest)

# Tests for the m x c network kernels: version 5
# (.rxc_net_bound2_cpp, src/rxc_net_bound2.cpp) and the lean
# network-only kernel (.rxc_net_bound_lean_cpp,
# src/rxc_net_bound_lean.cpp). Both compute Fisher's exact test for
# an m x c table.
#
# References:
#   - complete enumeration in R of every table with the observed
#     margins, summed in log space, with the tolerance of fisher.test
#     (a table counts when P <= P_obs * (1 + 3.45254e-7));
#   - fisher.test (FEXACT);
#   - published p-values for problems 2 to 4 of Mehta and Patel
#     (1983), as printed to ten decimals in Aoki (2002, Table I).
#
# The kernels are reached through the namespace of an exported
# function, so this file does not name the package.

ns <- environment(net_g2_cpp)
v5 <- get('.rxc_net_bound2_cpp', envir = ns)
lean <- get('.rxc_net_bound_lean_cpp', envir = ns)
kernels <- list(v5 = v5, lean = lean)
as_int <- function(x) { storage.mode(x) <- 'integer'; x }
rel <- function(a, b) abs(a - b) / max(b, 1e-300)

.lse <- function(x) {
  if (!length(x)) return(-Inf)
  mx <- max(x)
  if (!is.finite(mx)) return(mx)
  mx + log(sum(exp(x - mx)))
}

# Exact p-value by listing every table with the margins of dat.
.enum_p <- function(dat) {
  r <- rowSums(dat)
  cs <- colSums(dat)
  m <- nrow(dat)
  k <- ncol(dat)
  lconst <- sum(lfactorial(r)) + sum(lfactorial(cs)) - lfactorial(sum(dat))
  lp_obs <- lconst - sum(lfactorial(dat))
  cut <- lp_obs + log1p(3.45254e-7)
  acc <- numeric(0)
  col_fill <- function(j, res, lp) {
    if (j == k) {
      lp <- lp - sum(lfactorial(res))
      if (lconst + lp <= cut) acc[length(acc) + 1L] <<- lconst + lp
      return(invisible())
    }
    cell <- function(i, left, res, lp) {
      if (i > m) {
        if (left == 0) col_fill(j + 1, res, lp)
        return(invisible())
      }
      rest <- if (i < m) sum(res[(i + 1):m]) else 0
      for (v in max(0, left - rest):min(res[i], left)) {
        r2 <- res
        r2[i] <- res[i] - v
        cell(i + 1, left - v, r2, lp - lfactorial(v))
      }
    }
    cell(1, cs[j], res, lp)
  }
  col_fill(1, r, 0)
  exp(.lse(acc))
}

# 1. Hand case: 2 x 2 with margins (4, 4) and (4, 4), observed
# [3 1; 1 3]. Tables x11 = 0..4 have weights 1, 16, 36, 16, 1 over 70;
# the observed has 16, so p = (1 + 16 + 16 + 1) / 70 = 34 / 70.
x22 <- as_int(matrix(c(3, 1, 1, 3), 2))
for (nm in names(kernels)) {
  expect_true(rel(kernels[[nm]](x22), 34 / 70) < 1e-13,
    info = sprintf('%s: 2 x 2 hand case 34/70', nm))
}

# 2. Published p-values (Aoki 2002, Table I), ten decimals.
pub <- list(
  mp2 = list(x = matrix(c(2, 1, 1, 1, 0, 3, 0, 2, 1, 1, 3, 1, 2, 1, 1, 2,
                          6, 1, 0, 0), 4), p = 0.0911177720),
  mp3 = list(x = matrix(c(2, 1, 1, 1, 0, 3, 0, 2, 1, 1, 3, 1, 2, 1, 1, 2,
                          6, 1, 0, 0, 5, 2, 0, 0), 4), p = 0.0453742835),
  mp4 = list(x = rbind(c(1, 1, 1, 0, 0, 0, 1, 2, 4),
                       c(4, 4, 4, 5, 5, 5, 6, 5, 0),
                       c(1, 1, 1, 0, 0, 0, 1, 2, 4)), p = 0.0353520690)
)
for (nm in names(pub)) for (kn in names(kernels)) {
  p <- kernels[[kn]](as_int(pub[[nm]]$x))
  expect_true(abs(p - pub[[nm]]$p) < 1e-10,
    info = sprintf('%s: %s matches the published p-value', kn, nm))
}

# 3. Edge tables against complete enumeration.
edge <- list(
  diag3 = diag(5, 3),
  id4 = diag(1, 4),
  const = matrix(2, 4, 4),
  zeros = matrix(c(3, 0, 2, 0, 0, 0, 1, 0, 4), 3),
  wide = matrix(c(2, 1, 0, 3, 1, 2, 0, 1, 4, 2, 1, 0, 1, 2), 2),
  zero_row = rbind(c(1, 2, 3), 0, c(2, 0, 1)),
  tied_rows = rbind(c(2, 1, 0), c(1, 1, 1), c(0, 1, 2), c(1, 0, 2)),
  tall = rbind(c(1, 0, 2), c(0, 2, 1), c(3, 0, 0), c(1, 1, 1),
               c(0, 0, 2), c(2, 1, 0))
)
for (nm in names(edge)) {
  x <- as_int(edge[[nm]])
  pe <- .enum_p(x)
  for (kn in names(kernels)) {
    expect_true(rel(kernels[[kn]](x), pe) < 1e-11,
      info = sprintf('%s: edge table %s against enumeration', kn, nm))
  }
}

# 4. Small p-value: diag(8, 3) has p near 1e-9.
x <- as_int(diag(8, 3))
pe <- .enum_p(x)
for (kn in names(kernels)) {
  expect_true(rel(kernels[[kn]](x), pe) < 1e-11,
    info = sprintf('%s: diag(8, 3) small p against enumeration', kn))
}

# 5. Random tables against enumeration (small totals) and against
# fisher.test (larger totals).
set.seed(20261130)
rand_tab <- function(m, k, n) {
  repeat {
    pr <- outer(rgamma(m, 2), rgamma(k, 2))
    x <- matrix(as.integer(rmultinom(1, n, pr / sum(pr))), m, k)
    if (all(rowSums(x) > 0) && all(colSums(x) > 0)) return(x)
  }
}
small_specs <- list(c(3, 3, 12), c(3, 4, 12), c(4, 4, 11), c(2, 5, 14),
                    c(5, 3, 11))
for (s in small_specs) for (r in 1:4) {
  x <- rand_tab(s[1], s[2], s[3])
  pe <- .enum_p(x)
  for (kn in names(kernels)) {
    expect_true(rel(kernels[[kn]](x), pe) < 1e-11,
      info = sprintf('%s: random %dx%d n=%d (%d) against enumeration',
        kn, s[1], s[2], s[3], r))
  }
}
big_specs <- list(c(3, 3, 40), c(4, 3, 36), c(4, 4, 30), c(5, 5, 30),
                  c(6, 4, 30), c(3, 8, 30))
for (s in big_specs) for (r in 1:3) {
  x <- rand_tab(s[1], s[2], s[3])
  pf <- fisher.test(x, workspace = 2e7)$p.value
  for (kn in names(kernels)) {
    expect_true(abs(kernels[[kn]](x) - pf) < 1e-9,
      info = sprintf('%s: random %dx%d n=%d (%d) against fisher.test',
        kn, s[1], s[2], s[3], r))
  }
}

# 6. The two kernels agree closely, and the p-value does not depend on
# the order of rows and columns or on transposition.
x <- as_int(pub$mp3$x)
expect_true(rel(v5(x), lean(x)) < 1e-12, info = 'v5 and lean agree on mp3')
xp <- x[c(3, 1, 4, 2), rev(seq_len(ncol(x)))]
for (kn in names(kernels)) {
  expect_true(rel(kernels[[kn]](xp), kernels[[kn]](x)) < 1e-12,
    info = sprintf('%s: invariant to row and column order', kn))
  expect_true(rel(kernels[[kn]](t(x)), kernels[[kn]](x)) < 1e-12,
    info = sprintf('%s: invariant to transposition', kn))
}

# 7. Trivial tables return 1.
for (kn in names(kernels)) {
  expect_equal(kernels[[kn]](as_int(matrix(1:3, 1))), 1,
    info = sprintf('%s: one row gives p = 1', kn))
  expect_equal(kernels[[kn]](as_int(matrix(c(3, 0, 0, 0), 2))), 1,
    info = sprintf('%s: one nonzero cell gives p = 1', kn))
}

# 8. Statistics output of version 5.
st <- v5(as_int(pub$mp2$x), stats = TRUE)
expect_true(is.list(st) && all(c('p', 'layers') %in% names(st)),
  info = 'v5 stats = TRUE returns p and per-layer counts')
expect_equal(st$p, v5(as_int(pub$mp2$x)),
  info = 'v5 stats = TRUE returns the same p-value')

# 9. Input errors.
for (kn in names(kernels)) {
  bad <- as_int(matrix(c(1, -1, 2, 3), 2))
  expect_error(kernels[[kn]](bad), 'non-negative',
    info = sprintf('%s: negative entries are refused', kn))
  na <- as_int(matrix(c(1, NA, 2, 3), 2))
  expect_error(kernels[[kn]](na), 'NA',
    info = sprintf('%s: NA entries are refused', kn))
}
# Nine rows with totals of 300 need 9 bits each, 81 bits in all.
expect_error(v5(as_int(diag(300, 9))), 'too large',
  info = 'v5: a table whose state needs more than 64 bits is refused')

# 10. Orientation rule of version 5 (2026-12-18): the states are built
# from the longer margin when it is longer by one to three totals and
# at least three of its totals repeat. These tables meet the rule; the
# p-value must not depend on which margin forms the states.
orient <- list(
  as_int(rbind(c(2, 1, 0, 1, 2), c(0, 2, 1, 1, 0), c(1, 0, 2, 1, 1))),
  as_int(rbind(c(3, 0, 1, 2), c(0, 2, 1, 1), c(1, 2, 0, 1))),
  as_int(rbind(c(1, 0, 1, 0, 2, 0), c(1, 1, 0, 1, 0, 1),
    c(0, 1, 1, 1, 0, 1))))
for (i in seq_along(orient)) {
  x <- orient[[i]]
  e <- .enum_p(x)
  expect_true(rel(v5(x), e) < 1e-12,
    info = sprintf('v5: orientation table %d matches enumeration', i))
  expect_true(rel(v5(t(x)), e) < 1e-12,
    info = sprintf('v5: orientation table %d transposed matches', i))
}
# The longer margin would need 13 bits for each of five totals (65 in
# all), so the rule must keep the shorter margin instead of refusing.
big <- as_int(rbind(c(1500, 1500, 1500, 1500, 1500),
  c(2000, 2000, 2000, 2000, 2000), c(1000, 1000, 1000, 1000, 1001)))
expect_silent(pb <- v5(big),
  info = 'v5: rule falls back to the shorter margin past 64 bits')
expect_true(pb > 0.99,
  info = 'v5: near-independent large table gives p near 1')

# 11. The user-facing entry point. net_tree_cpp, and the r x c arms of
# net_vander_cpp and net_dp_cpp, run NetTree; they must agree with
# fisher.test on r x c tables, including one the orientation rule
# flips and one given as a double matrix.
rxc_tabs <- list(pub$mp2$x, orient[[1]], t(orient[[1]]),
  matrix(c(3, 1, 0, 2, 2, 1, 0, 4, 1, 2, 0, 3), 3))
for (i in seq_along(rxc_tabs)) {
  x <- rxc_tabs[[i]]
  ref <- stats::fisher.test(x)$p.value
  for (fn in c("net_tree_cpp", "net_vander_cpp", "net_dp_cpp")) {
    expect_true(rel(get(fn)(x)$p.value, ref) < 1e-10,
      info = sprintf("%s agrees with fisher.test on r x c table %d", fn, i))
  }
}
expect_inherits(net_tree_cpp(pub$mp2$x), "htest",
  info = "net_tree_cpp returns an htest object")
# A table whose network state needs more than 64 bits: the kernel
# refuses it, and the entry points fall back to the tree kernel, as
# they answered such tables before NetTree became their kernel.
wide_state <- diag(300, 9)
for (fn in c("net_tree_cpp", "net_vander_cpp", "net_dp_cpp")) {
  expect_silent(pv <- get(fn)(wide_state)$p.value,
    info = sprintf("%s falls back past 64-bit state keys", fn))
  expect_true(pv >= 0 && pv < 1e-100,
    info = sprintf("%s: diagonal 9 x 9 table gives a tiny p-value", fn))
}

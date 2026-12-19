# explore_special_cases.R
# Identify structural properties that predict computational cost.
#
# We examine several potential special cases:
# 1. All rows equal (already shown: trivially fast)
# 2. Rows come in k distinct groups (partial symmetry)
# 3. Many rows with margin 1 ("binary rows")
# 4. One dominant row (one large, rest small)
# 5. All rows have margin <= 2 ("small-margin")
# 6. Column margin ratio (c1/c2 far from 1)

library(fisherexacttestrx2)

bench <- function(fn, dat, reps = 3) {
  fn(dat)  # warmup
  t <- system.time(for (i in seq_len(reps)) fn(dat))[3]
  t / reps
}

# ---- Helper: make table with given margins and "moderate"
#      observed values (near proportional allocation) ----

make_table <- function(r_vec, c1_frac = 0.5) {
  m <- length(r_vec)
  n <- sum(r_vec)
  c1 <- round(n * c1_frac)
  y <- pmin(r_vec, round(r_vec * c1 / n))
  rem <- c1 - sum(y)
  if (rem > 0) {
    for (i in seq_along(y)) {
      add <- min(rem, r_vec[i] - y[i])
      y[i] <- y[i] + add
      rem <- rem - add
      if (rem == 0) break
    }
  } else if (rem < 0) {
    for (i in rev(seq_along(y))) {
      sub <- min(-rem, y[i])
      y[i] <- y[i] - sub
      rem <- rem + sub
      if (rem == 0) break
    }
  }
  cbind(y, r_vec - y)
}

make_extreme_table <- function(r_vec, c1_frac = 0.5) {
  m <- length(r_vec)
  n <- sum(r_vec)
  c1 <- round(n * c1_frac)
  # Put all mass in first column for first rows
  y <- rep(0L, m)
  rem <- c1
  for (i in seq_len(m)) {
    y[i] <- min(rem, r_vec[i])
    rem <- rem - y[i]
    if (rem == 0) break
  }
  cbind(y, r_vec - y)
}

cat("=== Special Case Analysis ===\n\n")

# --- Case 1: All r_i = 1 ("binary rows") ---
cat("--- Case 1: Binary rows (all r_i = 1) ---\n")
cat("Equivalent to 2x2 table with counts.\n")
cat("fisher.test can do this in O(1).\n\n")

for (m in c(5, 10, 15, 20)) {
  r_vec <- rep(1, m)
  dat_mod <- make_table(r_vec, 0.4)
  dat_ext <- make_extreme_table(r_vec, 0.3)
  t_mod <- bench(net_dp_cpp, dat_mod)
  t_ext <- bench(net_dp_cpp, dat_ext)
  tf_mod <- bench(function(d) fisher.test(d), dat_mod)
  cat(sprintf("  m=%3d: net_dp=%.5fs fisher=%.5fs",
    m, t_mod, tf_mod))
  cat(sprintf("  (extreme: %.5fs)\n", t_ext))
}

# --- Case 2: All r_i <= 2 ("small margins") ---
cat("\n--- Case 2: Small margins (all r_i <= 2) ---\n\n")

for (m in c(5, 8, 10, 15, 20)) {
  r_vec <- rep(2, m)
  dat <- make_table(r_vec, 0.4)
  tn <- bench(net_dp_cpp, dat)
  tc <- bench(tree_memo_c, dat)
  tf <- bench(function(d) fisher.test(d), dat)
  cat(sprintf("  m=%2d r=2: net=%.5fs tree=%.5fs",
    m, tn, tc))
  cat(sprintf(" fisher=%.5fs\n", tf))
}

# --- Case 3: One dominant row ---
cat("\n--- Case 3: One dominant row ---\n")
cat("One row has large margin, rest are small.\n\n")

for (m in c(5, 8, 10)) {
  r_small <- rep(3, m - 1)
  r_big <- sum(r_small) * 2
  r_vec <- c(r_big, r_small)
  dat <- make_table(r_vec, 0.4)
  tn <- bench(net_dp_cpp, dat)
  tc <- bench(tree_memo_c, dat)
  tf <- bench(function(d) fisher.test(d), dat)
  cat(sprintf("  m=%2d r_big=%3d r_small=3: ",
    m, r_big))
  cat(sprintf("net=%.5fs tree=%.5fs fisher=%.5fs\n",
    tn, tc, tf))
}

# --- Case 4: k distinct row-margin groups ---
cat("\n--- Case 4: Groups of equal margins ---\n")
cat("k distinct margin values, each repeated.\n\n")

for (m in c(8, 10, 12)) {
  # 2 groups: half with r=5, half with r=15
  n_half <- m %/% 2
  r_vec <- c(rep(5, n_half), rep(15, m - n_half))
  dat <- make_table(r_vec, 0.4)
  tn <- bench(net_dp_cpp, dat)
  tc <- bench(tree_memo_c, dat)
  tf <- bench(function(d) fisher.test(d), dat)
  cat(sprintf("  m=%2d [5x%d, 15x%d]: ", m,
    n_half, m - n_half))
  cat(sprintf("net=%.5fs tree=%.5fs fisher=%.5fs\n",
    tn, tc, tf))
}

for (m in c(9, 12, 15)) {
  # 3 groups: r=3, r=8, r=15
  g <- m %/% 3
  r_vec <- c(rep(3, g), rep(8, g), rep(15, m - 2 * g))
  dat <- make_table(r_vec, 0.4)
  tn <- bench(net_dp_cpp, dat)
  tc <- bench(tree_memo_c, dat)
  tf <- bench(function(d) fisher.test(d), dat)
  cat(sprintf("  m=%2d [3x%d, 8x%d, 15x%d]: ",
    m, g, g, m - 2 * g))
  cat(sprintf("net=%.5fs tree=%.5fs fisher=%.5fs\n",
    tn, tc, tf))
}

# --- Case 5: Column imbalance ---
cat("\n--- Case 5: Effect of column imbalance ---\n")
cat("Same row margins, varying c1/n ratio.\n\n")

m <- 8
r_vec <- c(5, 8, 12, 15, 10, 7, 20, 3)
for (frac in c(0.1, 0.2, 0.3, 0.4, 0.5)) {
  dat <- make_table(r_vec, frac)
  tn <- bench(net_dp_cpp, dat, reps = 2)
  tc <- bench(tree_memo_c, dat, reps = 2)
  tf <- bench(function(d) fisher.test(d), dat, reps = 2)
  cat(sprintf("  c1/n=%.1f: net=%.5fs tree=%.5fs",
    frac, tn, tc))
  cat(sprintf(" fisher=%.5fs\n", tf))
}

# --- Case 6: "Nearly forced" tables ---
cat("\n--- Case 6: Nearly forced ---\n")
cat("Most rows have narrow feasibility interval.\n\n")

for (m in c(8, 10, 12)) {
  # Large margins + small c1 = most y_i forced to 0
  r_vec <- rep(20, m)
  n <- sum(r_vec)
  c1 <- m  # very small c1 relative to n
  y <- rep(0, m)
  y[1:c1] <- 1
  dat <- cbind(y, r_vec - y)
  tn <- bench(net_dp_cpp, dat)
  tc <- bench(tree_memo_c, dat)
  tf <- bench(function(d) fisher.test(d), dat)
  cat(sprintf("  m=%2d r=20 c1=%2d: net=%.5fs",
    m, c1, tn))
  cat(sprintf(" tree=%.5fs fisher=%.5fs\n", tc, tf))
}

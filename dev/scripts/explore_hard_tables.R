# explore_hard_tables.R
# Construct tables that stress-test current algorithms.
# Goal: identify structural features that predict difficulty.

library(fisherexacttestrx2)

bench <- function(fn, dat, reps = 3) {
  fn(dat)
  t <- system.time(for (i in seq_len(reps)) fn(dat))[3]
  t / reps
}

make_table <- function(r_vec, c1) {
  m <- length(r_vec)
  y <- pmin(r_vec, round(r_vec * c1 / sum(r_vec)))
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

cat("=== Hard table construction ===\n\n")
cat("Varying m and max(r) with spread margins.\n")
cat("Observed table near proportional allocation ",
    "(hardest for pruning).\n\n")

cat(sprintf("%-30s %8s %8s %8s  %s\n",
  "config", "net_dp", "tree_c", "fisher", "margins"))
cat(strrep("-", 95), "\n")

set.seed(123)

for (m in c(6, 8, 10, 12, 15)) {
  for (r_max in c(10, 15, 20)) {
    if (m > 12 && r_max > 15) next  # skip very slow
    r_vec <- sample(3:r_max, m, replace = TRUE)
    n <- sum(r_vec)
    c1 <- n %/% 2
    dat <- make_table(r_vec, c1)

    tn <- bench(net_dp_cpp, dat, reps = 1)
    tc <- bench(tree_memo_c, dat, reps = 1)
    tf <- bench(function(d) fisher.test(d), dat, reps = 1)

    label <- sprintf("m=%2d rmax=%2d n=%3d c1=%3d",
      m, r_max, n, c1)
    margins <- paste(sort(r_vec), collapse = ",")
    cat(sprintf("%-30s %7.4fs %7.4fs %7.4fs  %s\n",
      label, tn, tc, tf, margins))
  }
}

cat("\n=== Key test: how many distinct r values matter ===\n")
cat("Same n and m, but with 1, 2, 3, or m distinct margins.\n\n")

m <- 10
n_target <- 100

cat(sprintf("%-40s %8s %8s %8s\n",
  "config", "net_dp", "tree_c", "fisher"))
cat(strrep("-", 75), "\n")

# 1 distinct value
r_vec <- rep(n_target %/% m, m)
r_vec[1] <- r_vec[1] + n_target - sum(r_vec)
c1 <- sum(r_vec) %/% 2
dat <- make_table(r_vec, c1)
tn <- bench(net_dp_cpp, dat, reps = 1)
tc <- bench(tree_memo_c, dat, reps = 1)
tf <- bench(function(d) fisher.test(d), dat, reps = 1)
cat(sprintf("  1 distinct (all ~%d)               %7.4fs %7.4fs %7.4fs\n",
  n_target %/% m, tn, tc, tf))

# 2 distinct values
r_vec <- c(rep(5, 5), rep(15, 5))
c1 <- sum(r_vec) %/% 2
dat <- make_table(r_vec, c1)
tn <- bench(net_dp_cpp, dat, reps = 1)
tc <- bench(tree_memo_c, dat, reps = 1)
tf <- bench(function(d) fisher.test(d), dat, reps = 1)
cat(sprintf("  2 distinct (5x5, 15x5)            %7.4fs %7.4fs %7.4fs\n",
  tn, tc, tf))

# 3 distinct values
r_vec <- c(rep(4, 3), rep(10, 4), rep(18, 3))
c1 <- sum(r_vec) %/% 2
dat <- make_table(r_vec, c1)
tn <- bench(net_dp_cpp, dat, reps = 1)
tc <- bench(tree_memo_c, dat, reps = 1)
tf <- bench(function(d) fisher.test(d), dat, reps = 1)
cat(sprintf("  3 distinct (4x3, 10x4, 18x3)      %7.4fs %7.4fs %7.4fs\n",
  tn, tc, tf))

# 5 distinct values
r_vec <- c(rep(3, 2), rep(7, 2), rep(11, 2),
  rep(15, 2), rep(19, 2))
c1 <- sum(r_vec) %/% 2
dat <- make_table(r_vec, c1)
tn <- bench(net_dp_cpp, dat, reps = 1)
tc <- bench(tree_memo_c, dat, reps = 1)
tf <- bench(function(d) fisher.test(d), dat, reps = 1)
cat(sprintf("  5 distinct (3,7,11,15,19 x2)       %7.4fs %7.4fs %7.4fs\n",
  tn, tc, tf))

# 10 distinct values (all different)
set.seed(42)
r_vec <- sample(3:20, 10, replace = FALSE)
# Adjust to hit n_target
r_vec <- round(r_vec * n_target / sum(r_vec))
r_vec[10] <- n_target - sum(r_vec[1:9])
c1 <- sum(r_vec) %/% 2
dat <- make_table(r_vec, c1)
tn <- bench(net_dp_cpp, dat, reps = 1)
tc <- bench(tree_memo_c, dat, reps = 1)
tf <- bench(function(d) fisher.test(d), dat, reps = 1)
cat(sprintf("  10 distinct (all different)         %7.4fs %7.4fs %7.4fs\n",
  tn, tc, tf))

cat("\n=== Row margin 1 shortcut ===\n")
cat("When r_i = 1, row contributes choose(1, y_i).\n")
cat("y_i in {0,1}, so these rows partition into a\n")
cat("single 2x2 sub-table with known hypergeometric.\n\n")

for (m in c(8, 10, 12)) {
  n_ones <- m - 3
  r_vec <- c(rep(1, n_ones), 10, 12, 15)
  c1 <- sum(r_vec) %/% 2
  dat <- make_table(r_vec, c1)
  tn <- bench(net_dp_cpp, dat)
  tc <- bench(tree_memo_c, dat)
  tf <- bench(function(d) fisher.test(d), dat)
  cat(sprintf("  m=%2d (%d ones + 3 large): ", m, n_ones))
  cat(sprintf("net=%.5fs tree=%.5fs fisher=%.5fs\n",
    tn, tc, tf))
}

cat("\nCompare: same m but no r=1 rows:\n")
for (m in c(8, 10, 12)) {
  r_vec <- sample(5:15, m, replace = TRUE)
  c1 <- sum(r_vec) %/% 2
  dat <- make_table(r_vec, c1)
  tn <- bench(net_dp_cpp, dat)
  tc <- bench(tree_memo_c, dat)
  tf <- bench(function(d) fisher.test(d), dat)
  cat(sprintf("  m=%2d (all 5-15):    ", m))
  cat(sprintf("net=%.5fs tree=%.5fs fisher=%.5fs\n",
    tn, tc, tf))
}

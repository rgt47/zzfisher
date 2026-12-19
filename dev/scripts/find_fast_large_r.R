# find_fast_large_r.R
# For fixed m <= 6, how does tree_memo_c vs fisher.test
# scale as r values grow large?

library(fisherexacttestrx2)
library(microbenchmark)

bench_us <- function(fn, dat, times = 200) {
  mb <- microbenchmark(fn(dat), times = times, unit = "us")
  median(mb$time) / 1e3
}

make_table <- function(r_vec, c1) {
  m <- length(r_vec)
  n <- sum(r_vec)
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

cat("=== Scaling with r for fixed m ===\n")
cat("Balanced columns (c1 = n/2), proportional observed.\n\n")

for (m in c(3, 4, 5, 6)) {
  cat(sprintf("--- m = %d ---\n", m))
  cat(sprintf("  %-12s %8s %8s %7s\n",
    "r_range", "tree_c", "fisher", "ratio"))
  cat("  ", strrep("-", 45), "\n")

  for (r_scale in c(5, 10, 20, 50, 100, 200, 500,
                     1000, 2000)) {
    set.seed(m * 1000 + r_scale)
    r_vec <- sample(
      max(2, r_scale %/% 2):r_scale, m, replace = TRUE)
    n <- sum(r_vec)
    c1 <- n %/% 2
    dat <- make_table(r_vec, c1)

    tc <- bench_us(tree_memo_c, dat, times = 100)
    tf <- bench_us(function(d) fisher.test(d), dat,
      times = 100)
    ratio <- tf / tc

    label <- sprintf("%d-%d", min(r_vec), max(r_vec))
    cat(sprintf("  %-12s %7.1fus %7.1fus %6.2fx\n",
      label, tc, tf, ratio))
  }
  cat("\n")
}

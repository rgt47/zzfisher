# find_fast_small_r.R
# For small r values, how far can m go before fisher.test wins?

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

cat("=== Small r, increasing m ===\n")
cat("Balanced columns (c1 = n/2), proportional observed.\n\n")

for (r_val in c(2, 3, 4, 5, 8, 10, 15)) {
  cat(sprintf("--- all r_i = %d ---\n", r_val))
  cat(sprintf("  %-6s %8s %8s %7s   n\n",
    "m", "tree_c", "fisher", "ratio"))
  cat("  ", strrep("-", 42), "\n")

  for (m in c(3, 4, 5, 6, 7, 8, 9, 10, 12, 15, 20)) {
    if (m > 20) next
    r_vec <- rep(r_val, m)
    n <- sum(r_vec)
    c1 <- n %/% 2
    dat <- make_table(r_vec, c1)

    tc <- bench_us(tree_memo_c, dat, times = 100)
    tf <- bench_us(function(d) fisher.test(d), dat,
      times = 100)
    ratio <- tf / tc

    cat(sprintf("  %-6d %7.1fus %7.1fus %6.2fx  %4d\n",
      m, tc, tf, ratio, n))
  }
  cat("\n")
}

cat("=== Mixed small r (spread margins 2-5) ===\n\n")

cat(sprintf("  %-6s %8s %8s %7s   margins\n",
  "m", "tree_c", "fisher", "ratio"))
cat("  ", strrep("-", 55), "\n")

set.seed(99)
for (m in c(3, 4, 5, 6, 7, 8, 9, 10, 12, 15, 20)) {
  if (m > 20) next
  r_vec <- sample(2:5, m, replace = TRUE)
  n <- sum(r_vec)
  c1 <- n %/% 2
  dat <- make_table(r_vec, c1)

  tc <- bench_us(tree_memo_c, dat, times = 100)
  tf <- bench_us(function(d) fisher.test(d), dat,
    times = 100)
  ratio <- tf / tc

  cat(sprintf("  %-6d %7.1fus %7.1fus %6.2fx   %s\n",
    m, tc, tf, ratio,
    paste(r_vec, collapse = ",")))
}

cat("\n=== Mixed small r (spread margins 2-8) ===\n\n")

cat(sprintf("  %-6s %8s %8s %7s   margins\n",
  "m", "tree_c", "fisher", "ratio"))
cat("  ", strrep("-", 55), "\n")

set.seed(77)
for (m in c(3, 4, 5, 6, 7, 8, 9, 10, 12, 15, 20)) {
  if (m > 20) next
  r_vec <- sample(2:8, m, replace = TRUE)
  n <- sum(r_vec)
  c1 <- n %/% 2
  dat <- make_table(r_vec, c1)

  tc <- bench_us(tree_memo_c, dat, times = 100)
  tf <- bench_us(function(d) fisher.test(d), dat,
    times = 100)
  ratio <- tf / tc

  cat(sprintf("  %-6d %7.1fus %7.1fus %6.2fx   %s\n",
    m, tc, tf, ratio,
    paste(r_vec, collapse = ",")))
}

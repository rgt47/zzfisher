# find_fast_small_r2.R
# Focused: for each r, find the crossover m.
# Bail early once tree_memo_c is 10x slower than fisher.

library(fisherexacttestrx2)
library(microbenchmark)

bench_us <- function(fn, dat, times = 100) {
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

cat("=== Crossover m for each r (equal margins) ===\n\n")
cat(sprintf("%-6s  ", "m"))
for (r_val in c(2, 3, 4, 5, 8, 10, 15, 20)) {
  cat(sprintf("%8s", paste0("r=", r_val)))
}
cat("\n", strrep("-", 72), "\n")

for (m in c(3:12, 15, 20)) {
  if (m > 20) next
  cat(sprintf("%-6d  ", m))
  for (r_val in c(2, 3, 4, 5, 8, 10, 15, 20)) {
    r_vec <- rep(r_val, m)
    n <- sum(r_vec)
    c1 <- n %/% 2
    dat <- make_table(r_vec, c1)

    # Quick pre-check: if tree_memo_c takes > 100ms,
    # just report ">100ms"
    t0 <- system.time(tree_memo_c(dat))[3]
    if (t0 > 0.1) {
      cat(sprintf("  %5s ", ">100ms"))
      next
    }

    tc <- bench_us(tree_memo_c, dat, times = 50)
    tf <- bench_us(function(d) fisher.test(d), dat,
      times = 50)
    ratio <- tf / tc

    if (ratio >= 1) {
      cat(sprintf("  %5.1fx ", ratio))
    } else {
      cat(sprintf("  %5.2fx", ratio))
    }
  }
  cat("\n")
}

cat("\n=== Mixed margins (sample from 2:r_max) ===\n\n")
cat(sprintf("%-6s  ", "m"))
for (r_max in c(3, 5, 8, 10, 15)) {
  cat(sprintf("%10s", paste0("r<=", r_max)))
}
cat("\n", strrep("-", 62), "\n")

set.seed(42)
for (m in c(3:12, 15, 20)) {
  if (m > 20) next
  cat(sprintf("%-6d  ", m))
  for (r_max in c(3, 5, 8, 10, 15)) {
    r_vec <- sample(2:r_max, m, replace = TRUE)
    n <- sum(r_vec)
    c1 <- n %/% 2
    dat <- make_table(r_vec, c1)

    t0 <- system.time(tree_memo_c(dat))[3]
    if (t0 > 0.1) {
      cat(sprintf("    %5s ", ">100ms"))
      next
    }

    tc <- bench_us(tree_memo_c, dat, times = 50)
    tf <- bench_us(function(d) fisher.test(d), dat,
      times = 50)
    ratio <- tf / tc

    if (ratio >= 1) {
      cat(sprintf("    %5.1fx ", ratio))
    } else {
      cat(sprintf("    %5.2fx", ratio))
    }
  }
  cat("\n")
}

# find_fast_tables2.R
# Find r < 8 tables where tree_memo_c beats fisher.test.
# Uses microbenchmark for sub-microsecond resolution.

library(fisherexacttestrx2)

if (!requireNamespace("microbenchmark", quietly = TRUE))
  install.packages("microbenchmark")
library(microbenchmark)

bench_us <- function(fn, dat, times = 200) {
  mb <- microbenchmark(fn(dat), times = times,
    unit = "us")
  median(mb$time) / 1e3  # return median in microseconds
}

set.seed(1)

results <- data.frame(
  label = character(), m = integer(),
  tree_us = numeric(), fisher_us = numeric(),
  ratio = numeric(), stringsAsFactors = FALSE)

cat("Scanning random tables (m=3..7, r=2..30)...\n\n")

for (trial in 1:300) {
  m <- sample(3:7, 1)
  r_vec <- sample(2:30, m, replace = TRUE)
  n <- sum(r_vec)
  c1 <- sample(1:(n - 1), 1)
  c1 <- min(c1, n - c1)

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
  if (any(y < 0) || any(y > r_vec) || sum(y) != c1) next
  dat <- cbind(y, r_vec - y)

  tc <- bench_us(tree_memo_c, dat, times = 100)
  tf <- bench_us(function(d) fisher.test(d), dat,
    times = 100)

  ratio <- tf / tc
  label <- sprintf("m=%d r=(%s) c1=%d",
    m, paste(r_vec, collapse = ","), c1)

  results[nrow(results) + 1, ] <- list(
    label = label, m = m,
    tree_us = tc, fisher_us = tf, ratio = ratio)
}

cat(sprintf("%-42s %8s %8s %7s\n",
  "table", "tree_us", "fisher", "ratio"))
cat(strrep("-", 72), "\n")

# Show all where tree_memo_c wins
wins <- results[results$ratio > 1, ]
wins <- wins[order(wins$ratio, decreasing = TRUE), ]

for (i in seq_len(min(30, nrow(wins)))) {
  w <- wins[i, ]
  cat(sprintf("%-42s %7.1fus %7.1fus %6.2fx\n",
    w$label, w$tree_us, w$fisher_us, w$ratio))
}

cat(sprintf("\nTotal: %d/%d tables where tree_c < fisher\n",
  nrow(wins), nrow(results)))
cat(sprintf("Win rate by m:\n"))
for (mm in 3:7) {
  sub <- results[results$m == mm, ]
  nw <- sum(sub$ratio > 1)
  cat(sprintf("  m=%d: %d/%d (%.0f%%)\n",
    mm, nw, nrow(sub), 100 * nw / max(1, nrow(sub))))
}

# Top 5 with constructor code
cat("\n=== Top 5 tables (with reproducible code) ===\n\n")

set.seed(1)
top5_printed <- 0
for (trial in 1:300) {
  m <- sample(3:7, 1)
  r_vec <- sample(2:30, m, replace = TRUE)
  n <- sum(r_vec)
  c1 <- sample(1:(n - 1), 1)
  c1 <- min(c1, n - c1)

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
  if (any(y < 0) || any(y > r_vec) || sum(y) != c1) next
  dat <- cbind(y, r_vec - y)

  label <- sprintf("m=%d r=(%s) c1=%d",
    m, paste(r_vec, collapse = ","), c1)
  idx <- which(wins$label == label)
  if (length(idx) > 0 && top5_printed < 5) {
    top5_printed <- top5_printed + 1
    w <- wins[idx[1], ]
    cat(sprintf("%d. %s  (%.1fus vs %.1fus, %.2fx)\n",
      top5_printed, label, w$tree_us, w$fisher_us,
      w$ratio))
    cat(sprintf("   dat <- matrix(c(%s), nrow=%d)\n\n",
      paste(as.integer(dat), collapse = ","), m))
  }
  if (top5_printed >= 5) break
}

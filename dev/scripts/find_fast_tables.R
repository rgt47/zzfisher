# find_fast_tables.R
# Find tables with r < 8 rows where tree_memo_c beats fisher.test.

library(fisherexacttestrx2)

bench <- function(fn, dat, reps = 50) {
  fn(dat)
  t <- system.time(for (i in seq_len(reps)) fn(dat))[3]
  t / reps
}

set.seed(1)

cat(sprintf("%-40s %10s %10s %8s\n",
  "table", "tree_c", "fisher", "ratio"))
cat(strrep("-", 75), "\n")

winners <- list()

for (trial in 1:500) {
  m <- sample(3:7, 1)
  r_vec <- sample(2:30, m, replace = TRUE)
  n <- sum(r_vec)
  c1 <- sample(1:(n - 1), 1)
  c1 <- min(c1, n - c1)  # use smaller column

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

  tc <- bench(tree_memo_c, dat, reps = 20)
  tf <- bench(function(d) fisher.test(d), dat, reps = 20)

  if (tc < tf && tf > 0) {
    ratio <- tf / tc
    label <- sprintf("m=%d r=(%s) c1=%d",
      m, paste(r_vec, collapse = ","), c1)
    cat(sprintf("%-40s %9.6fs %9.6fs %7.2fx\n",
      label, tc, tf, ratio))
    winners[[length(winners) + 1]] <- list(
      dat = dat, label = label, tc = tc, tf = tf,
      ratio = ratio, m = m, r = r_vec, c1 = c1)
  }

  if (length(winners) >= 20) break
}

cat("\n=== Top 5 by ratio ===\n\n")
ratios <- sapply(winners, function(w) w$ratio)
top5 <- order(ratios, decreasing = TRUE)[1:min(5,
  length(winners))]

for (idx in top5) {
  w <- winners[[idx]]
  cat(sprintf("%s\n  tree_c=%.6fs fisher=%.6fs (%.2fx)\n",
    w$label, w$tc, w$tf, w$ratio))
  cat("  dat <- matrix(c(",
    paste(as.integer(w$dat), collapse = ","),
    "), nrow=", w$m, ")\n\n", sep = "")
}

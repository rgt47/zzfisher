# benchmark_rx2_vs_v2.R
# Compare performance of rx2 (original) vs rx2_v2 (with S3 and S5)

source("R/tree_v1.R")
source("R/tree_v2.R")

# Generate random r x 2 table
random_table <- function(r, N, C1_frac = 0.5, heterogeneity = 1) {
  C1 <- round(N * C1_frac)

  if (heterogeneity == 0) {
    R <- rep(N / r, r)
  } else {
    R <- rgamma(r, shape = 1 / heterogeneity, rate = 1)
    R <- round(R / sum(R) * N)
  }
  R[1] <- R[1] + (N - sum(R))
  R <- pmax(R, 1)

  y <- numeric(r)
  remaining <- C1
  for (i in 1:(r - 1)) {
    max_i <- min(R[i], remaining)
    min_i <- max(0, remaining - sum(R[(i + 1):r]))
    if (min_i > max_i) min_i <- max_i
    y[i] <- sample(min_i:max_i, 1)
    remaining <- remaining - y[i]
  }
  y[r] <- remaining

  dat <- cbind(y, R - y)
  if (any(dat < 0)) return(NULL)
  dat
}

# Benchmark one table
benchmark_one <- function(dat, n_rep = 10) {
  t1 <- system.time(for (i in 1:n_rep) rx2(dat))[["elapsed"]] / n_rep
  t2 <- system.time(for (i in 1:n_rep) rx2_v2(dat))[["elapsed"]] / n_rep

  # Avoid division by zero - use small floor for timing
  t1 <- max(t1, 1e-6)
  t2 <- max(t2, 1e-6)

  R <- rowSums(dat)
  C <- colSums(dat)
  N <- sum(dat)

  list(
    r = nrow(dat),
    N = N,
    C1 = C[1],
    C_ratio = min(C) / max(C),
    cv_R = sd(R) / mean(R),
    time_rx2 = t1,
    time_v2 = t2,
    speedup = t1 / t2
  )
}

# Run benchmark suite
run_benchmark <- function() {
  results <- list()
  idx <- 1

  cat("Running benchmarks...\n")
  cat("Comparing rx2 (original) vs rx2_v2 (S3 + S5)\n\n")

  for (r in c(3, 4, 5, 6)) {
    for (N in c(10, 20, 30)) {
      for (C1_frac in c(0.15, 0.3, 0.5)) {
        for (het in c(0.5, 1, 2)) {
          for (rep in 1:3) {
            dat <- random_table(r, N, C1_frac, het)
            if (is.null(dat)) next

            res <- tryCatch(
              benchmark_one(dat, n_rep = 5),
              error = function(e) NULL
            )

            if (!is.null(res)) {
              results[[idx]] <- res
              idx <- idx + 1
            }
          }
        }
      }
    }
    cat("  Completed r =", r, "\n")
  }

  do.call(rbind, lapply(results, as.data.frame))
}

# Main
set.seed(42)
df <- run_benchmark()

cat("\n")
cat(paste(rep("=", 60), collapse = ""), "\n")
cat("RESULTS SUMMARY\n")
cat(paste(rep("=", 60), collapse = ""), "\n\n")

cat("Overall:\n")
cat("  Mean speedup (v2 vs original):", round(mean(df$speedup), 2), "x\n")
cat("  Median speedup:               ", round(median(df$speedup), 2), "x\n")
cat("  Range:                        ",
    round(min(df$speedup), 2), "x to", round(max(df$speedup), 2), "x\n\n")

cat("Speedup by number of rows (r):\n")
agg_r <- aggregate(speedup ~ r, data = df,
                   FUN = function(x) c(mean = mean(x), median = median(x)))
print(data.frame(r = agg_r$r,
                 mean = round(agg_r$speedup[, "mean"], 2),
                 median = round(agg_r$speedup[, "median"], 2)))

cat("\nSpeedup by column ratio (C1/C2 balance):\n")
df$C_ratio_bin <- cut(df$C_ratio, breaks = c(0, 0.25, 0.5, 1),
                      labels = c("unbalanced (<0.25)", "moderate (0.25-0.5)",
                                 "balanced (>0.5)"))
agg_c <- aggregate(speedup ~ C_ratio_bin, data = df,
                   FUN = function(x) c(mean = mean(x), median = median(x)))
print(data.frame(C_ratio = agg_c$C_ratio_bin,
                 mean = round(agg_c$speedup[, "mean"], 2),
                 median = round(agg_c$speedup[, "median"], 2)))

cat("\nSpeedup by row heterogeneity (CV of row margins):\n")
df$het_bin <- cut(df$cv_R, breaks = c(0, 0.3, 0.6, Inf),
                  labels = c("low (<0.3)", "medium (0.3-0.6)", "high (>0.6)"))
agg_h <- aggregate(speedup ~ het_bin, data = df,
                   FUN = function(x) c(mean = mean(x), median = median(x)))
print(data.frame(heterogeneity = agg_h$het_bin,
                 mean = round(agg_h$speedup[, "mean"], 2),
                 median = round(agg_h$speedup[, "median"], 2)))

cat("\nSpeedup by sample size (N):\n")
agg_n <- aggregate(speedup ~ N, data = df,
                   FUN = function(x) c(mean = mean(x), median = median(x)))
print(data.frame(N = agg_n$N,
                 mean = round(agg_n$speedup[, "mean"], 2),
                 median = round(agg_n$speedup[, "median"], 2)))

cat("\n")
cat(paste(rep("=", 60), collapse = ""), "\n")
cat("INTERPRETATION\n")
cat(paste(rep("=", 60), collapse = ""), "\n")
cat("
Speedup > 1 means rx2_v2 is faster than rx2.
Strategy S3 (column symmetry) helps most when columns are unbalanced.
Strategy S5 (suffix bounds) helps when early pruning is possible.
")

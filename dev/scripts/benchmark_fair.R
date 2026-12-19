# benchmark_fair.R
# Fair comparison: Rcpp vs fisher.test (both called from R, no process overhead)

library(microbenchmark)
library(fisherexacttestrx2)
source("R/tree_v3.R")

# Generate test tables
set.seed(42)
generate_table <- function(r, N) {
  R <- pmax(round(runif(r) * N / r), 1)
  R[1] <- R[1] + (N - sum(R))
  C1 <- round(N * runif(1, 0.2, 0.8))
  y <- numeric(r)
  remaining <- C1
  for (j in 1:(r - 1)) {
    max_j <- min(R[j], remaining)
    min_j <- max(0, remaining - sum(R[(j + 1):r]))
    if (min_j > max_j) min_j <- max_j
    y[j] <- sample(min_j:max_j, 1)
    remaining <- remaining - y[j]
  }
  y[r] <- remaining
  dat <- cbind(y, R - y)
  if (any(dat < 0)) return(NULL)
  dat
}

# Create tables of varying sizes
tables_small <- list()   # 3-4 rows, N=10-15
tables_medium <- list()  # 4-5 rows, N=15-25
tables_large <- list()   # 5-6 rows, N=25-40

for (i in 1:30) {
  dat <- generate_table(sample(3:4, 1), sample(10:15, 1))
  if (!is.null(dat)) tables_small[[length(tables_small) + 1]] <- dat
}
for (i in 1:30) {
  dat <- generate_table(sample(4:5, 1), sample(15:25, 1))
  if (!is.null(dat)) tables_medium[[length(tables_medium) + 1]] <- dat
}
for (i in 1:30) {
  dat <- generate_table(sample(5:6, 1), sample(25:40, 1))
  if (!is.null(dat)) tables_large[[length(tables_large) + 1]] <- dat
}

cat("Generated tables:\n")
cat("  Small (3-4 rows, N=10-15):", length(tables_small), "\n")
cat("  Medium (4-5 rows, N=15-25):", length(tables_medium), "\n")
cat("  Large (5-6 rows, N=25-40):", length(tables_large), "\n\n")

# Verify correctness
cat("=== CORRECTNESS CHECK ===\n")
max_diff <- 0
for (tables in list(tables_small, tables_medium, tables_large)) {
  for (dat in tables) {
    p_cpp <- rx2_v3_cpp(dat)
    p_r <- fisher.test(dat)$p.value
    max_diff <- max(max_diff, abs(p_cpp - p_r))
  }
}
cat("Max difference from fisher.test:", format(max_diff, scientific = TRUE), "\n\n")

# Benchmark function that processes all tables in a list
bench_fisher <- function(tables) {
  for (dat in tables) fisher.test(dat)$p.value
}
bench_rcpp <- function(tables) {
  for (dat in tables) rx2_v3_cpp(dat)
}
bench_pure_r <- function(tables) {
  for (dat in tables) rx2_v3(dat)
}

# Run benchmarks
cat("=== BENCHMARK (microbenchmark, 50 iterations) ===\n\n")

cat("--- Small tables (3-4 rows) ---\n")
mb_small <- microbenchmark(
  fisher.test = bench_fisher(tables_small),
  rx2_v3_cpp = bench_rcpp(tables_small),
  rx2_v3_R = bench_pure_r(tables_small),
  times = 50
)
print(mb_small)
cat("\n")

cat("--- Medium tables (4-5 rows) ---\n")
mb_medium <- microbenchmark(
  fisher.test = bench_fisher(tables_medium),
  rx2_v3_cpp = bench_rcpp(tables_medium),
  rx2_v3_R = bench_pure_r(tables_medium),
  times = 50
)
print(mb_medium)
cat("\n")

cat("--- Large tables (5-6 rows) ---\n")
mb_large <- microbenchmark(
  fisher.test = bench_fisher(tables_large),
  rx2_v3_cpp = bench_rcpp(tables_large),
  rx2_v3_R = bench_pure_r(tables_large),
  times = 50
)
print(mb_large)
cat("\n")

# Summary
cat("=== SUMMARY (median ms per batch) ===\n")
summary_df <- data.frame(
  size = c("small", "medium", "large"),
  fisher.test = c(median(mb_small$time[mb_small$expr == "fisher.test"]),
                  median(mb_medium$time[mb_medium$expr == "fisher.test"]),
                  median(mb_large$time[mb_large$expr == "fisher.test"])) / 1e6,
  rx2_v3_cpp = c(median(mb_small$time[mb_small$expr == "rx2_v3_cpp"]),
                 median(mb_medium$time[mb_medium$expr == "rx2_v3_cpp"]),
                 median(mb_large$time[mb_large$expr == "rx2_v3_cpp"])) / 1e6,
  rx2_v3_R = c(median(mb_small$time[mb_small$expr == "rx2_v3_R"]),
               median(mb_medium$time[mb_medium$expr == "rx2_v3_R"]),
               median(mb_large$time[mb_large$expr == "rx2_v3_R"])) / 1e6
)
summary_df$cpp_vs_fisher <- summary_df$fisher.test / summary_df$rx2_v3_cpp
summary_df$R_vs_fisher <- summary_df$fisher.test / summary_df$rx2_v3_R

print(summary_df, digits = 3)

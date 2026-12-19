#' Benchmark comparison: rx2 vs rx2_elegant vs fisher.test
#'
#' Compares execution time across 10 random r×2 tables

source("rx2_elegant.R")
source("rx2_joe.R")

set.seed(42)
n_tables <- 10
n_reps <- 3

# Generate test tables with varying sizes
tables <- lapply(1:n_tables, function(i) {
  r <- sample(4:8, 1)
  dat <- matrix(sample(0:8, r * 2, replace = TRUE), nrow = r)
  if (any(colSums(dat) == 0)) dat[1, which(colSums(dat) == 0)] <- 1
  dat
})

results <- data.frame(
  table_id = seq_len(n_tables),
  rows = sapply(tables, nrow),
  N = sapply(tables, sum),
  time_elegant = numeric(n_tables),
  time_joe = numeric(n_tables),
  time_fisher = numeric(n_tables),
  p_elegant = numeric(n_tables),
  p_joe = numeric(n_tables),
  p_fisher = numeric(n_tables)
)

cat("=== Benchmark: rx2_elegant vs rx2_joe vs fisher.test ===\n\n")
cat("Testing", n_tables, "random tables with", n_reps, "repetitions each\n\n")

for (i in seq_len(n_tables)) {
  dat <- tables[[i]]
  
  # Time rx2_elegant
  t_elegant <- system.time({
    for (j in seq_len(n_reps)) p_elegant <- rx2_elegant(dat)
  })["elapsed"] / n_reps
  
  # Time rx2_joe
  t_joe <- system.time({
    for (j in seq_len(n_reps)) p_joe <- rx2_joe(dat)
  })["elapsed"] / n_reps
  
  # Time fisher.test
  t_fisher <- system.time({
    for (j in seq_len(n_reps)) p_fisher <- fisher.test(dat)$p.value
  })["elapsed"] / n_reps
  
  results$time_elegant[i] <- t_elegant
  results$time_joe[i] <- t_joe
  results$time_fisher[i] <- t_fisher
  results$p_elegant[i] <- p_elegant
  results$p_joe[i] <- p_joe
  results$p_fisher[i] <- p_fisher
  
  cat(sprintf("Table %2d: %d×2, N=%2d | elegant: %7.3fms | joe: %7.3fms | fisher: %7.3fms\n",
              i, nrow(dat), sum(dat), t_elegant * 1000, t_joe * 1000, t_fisher * 1000))
}

cat("\n=== Summary ===\n\n")

cat("Total time (ms):\n")
cat(sprintf("  rx2_elegant: %8.2f\n", sum(results$time_elegant) * 1000))
cat(sprintf("  rx2_joe:     %8.2f\n", sum(results$time_joe) * 1000))
cat(sprintf("  fisher.test: %8.2f\n", sum(results$time_fisher) * 1000))

cat("\nSpeedup ratios:\n")
cat(sprintf("  elegant vs fisher: %.2fx\n", 
            sum(results$time_fisher) / sum(results$time_elegant)))
cat(sprintf("  joe vs fisher:     %.2fx\n", 
            sum(results$time_fisher) / sum(results$time_joe)))
cat(sprintf("  elegant vs joe:    %.2fx\n", 
            sum(results$time_joe) / sum(results$time_elegant)))

cat("\nP-value agreement (max |diff|):\n")
cat(sprintf("  elegant vs fisher: %.2e\n", max(abs(results$p_elegant - results$p_fisher))))
cat(sprintf("  joe vs fisher:     %.2e\n", max(abs(results$p_joe - results$p_fisher))))

cat("\n=== Detailed Results ===\n\n")
print(results[, c("table_id", "rows", "N", "time_elegant", "time_joe", "time_fisher")])

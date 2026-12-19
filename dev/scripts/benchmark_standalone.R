# benchmark_standalone.R
# Compare standalone C++ fisher_exact against R's fisher.test

# Path to standalone executable
exe_path <- "src/fisher_exact"

# Check executable exists
if (!file.exists(exe_path)) {
  stop("Executable not found. Compile first:\n",
       "  cd src && g++ -O3 -o fisher_exact fisher_exact_standalone.cpp -lm")
}

# Helper: call standalone executable with a table
fisher_exact_standalone <- function(dat) {
  # Convert matrix to command line args: c1_1 c2_1 c1_2 c2_2 ...
  args <- as.vector(t(dat))  # transpose then flatten (row-major)
  cmd <- paste(exe_path, paste(args, collapse = " "))
  result <- system(cmd, intern = TRUE)
  as.numeric(result)
}

# Verify correctness first
cat("=== CORRECTNESS CHECK ===\n")
test_tables <- list(
  matrix(c(0, 1, 3, 0, 2, 0, 1, 1), nrow = 4),
  matrix(c(2, 0, 1, 2, 0, 1, 2, 1), nrow = 4),
  matrix(c(1, 2, 3, 4, 5, 6), nrow = 3),
  matrix(c(5, 2, 10, 8), nrow = 2)
)

all_ok <- TRUE
for (i in seq_along(test_tables)) {
  dat <- test_tables[[i]]
  p_standalone <- fisher_exact_standalone(dat)
  p_r <- fisher.test(dat)$p.value
  diff <- abs(p_standalone - p_r)
  ok <- diff < 1e-9
  all_ok <- all_ok && ok
  cat(sprintf("Test %d: standalone=%.7f, R=%.7f, diff=%.2e %s\n",
              i, p_standalone, p_r, diff, ifelse(ok, "OK", "FAIL")))
}
if (!all_ok) stop("Correctness check failed!")
cat("\n")

# Generate random tables for benchmarking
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

# Benchmark parameters
n_tables <- 100
tables <- list()
for (i in 1:n_tables) {
  r <- sample(3:6, 1)
  N <- sample(10:30, 1)
  dat <- generate_table(r, N)
  if (!is.null(dat)) tables[[length(tables) + 1]] <- dat
}
cat("Generated", length(tables), "random tables\n\n")

# Benchmark R's fisher.test
cat("=== BENCHMARK ===\n")
n_rep <- 3

cat("Timing R fisher.test...\n")
t_r <- system.time({
  for (rep in 1:n_rep) {
    for (dat in tables) {
      fisher.test(dat)$p.value
    }
  }
})[["elapsed"]]

# Benchmark standalone (via system calls - includes overhead)
cat("Timing standalone (with system call overhead)...\n")
t_standalone_syscall <- system.time({
  for (rep in 1:n_rep) {
    for (dat in tables) {
      fisher_exact_standalone(dat)
    }
  }
})[["elapsed"]]

# Benchmark standalone in batch mode (write tables to file, process all at once)
cat("Timing standalone (batch mode)...\n")

# Write all tables to temp file
tmp_in <- tempfile()
tmp_out <- tempfile()
lines <- character(length(tables) * n_rep)
idx <- 1
for (rep in 1:n_rep) {
  for (dat in tables) {
    args <- as.vector(t(dat))
    lines[idx] <- paste(args, collapse = " ")
    idx <- idx + 1
  }
}
writeLines(lines, tmp_in)

# Create batch processing script
batch_cmd <- sprintf(
  "while read line; do %s $line; done < %s > %s",
  exe_path, tmp_in, tmp_out
)
t_standalone_batch <- system.time({
  system(batch_cmd, ignore.stdout = TRUE)
})[["elapsed"]]

# Cleanup
unlink(c(tmp_in, tmp_out))

# Report results
n_calls <- length(tables) * n_rep
cat("\n=== RESULTS ===\n")
cat(sprintf("Tables: %d, Repetitions: %d, Total calls: %d\n\n",
            length(tables), n_rep, n_calls))

cat(sprintf("R fisher.test:              %7.1f ms (%6.3f ms/call)\n",
            t_r * 1000, t_r * 1000 / n_calls))
cat(sprintf("Standalone (system calls):  %7.1f ms (%6.3f ms/call)\n",
            t_standalone_syscall * 1000, t_standalone_syscall * 1000 / n_calls))
cat(sprintf("Standalone (batch):         %7.1f ms (%6.3f ms/call)\n",
            t_standalone_batch * 1000, t_standalone_batch * 1000 / n_calls))

cat("\n=== SPEEDUP ===\n")
cat(sprintf("Standalone batch vs R:      %.2fx\n", t_r / t_standalone_batch))
cat(sprintf("R vs standalone syscall:    %.2fx (syscall overhead dominates)\n",
            t_standalone_syscall / t_r))

cat("\nNote: System call overhead (~1-2ms per call) dominates standalone timing.\n")
cat("For true C++ performance, use the Rcpp version or run standalone in batch.\n")

# Profiling script for rx2.R
# Identifies performance bottlenecks in joemn, joemx, and trv functions

source("rx2.R")

# ------------------------------------------------------------------------------
# Setup: Add call counters to track function invocations
# ------------------------------------------------------------------------------

# Store original functions
joemn_orig <- joemn
joemx_orig <- joemx
trv_orig <- trv

# Counters
reset_counters <- function() {
  call_counts <<- list(joemn = 0, joemx = 0, trv = 0)
  time_in_func <<- list(joemn = 0, joemx = 0, trv = 0)
}

# Wrapped versions with counting
joemn_counted <- function(k, dec, R0, C, N, y, d) {
  call_counts$joemn <<- call_counts$joemn + 1
  joemn_orig(k, dec, R0, C, N, y, d)
}

joemx_counted <- function(k, dec, x, C, N, y) {
  call_counts$joemx <<- call_counts$joemx + 1
  joemx_orig(k, dec, x, C, N, y)
}

trv_counted <- function(k, dec, x, C, y, ppp, N, xc, inc) {
  call_counts$trv <<- call_counts$trv + 1
  trv_orig(k, dec, x, C, y, ppp, N, xc, inc)
}

# Function to enable counting
enable_counting <- function() {
  joemn <<- joemn_counted
  joemx <<- joemx_counted
  trv <<- trv_counted
}

# Function to disable counting (restore originals)
disable_counting <- function() {
  joemn <<- joemn_orig
  joemx <<- joemx_orig
  trv <<- trv_orig
}

# ------------------------------------------------------------------------------
# Test case generators
# ------------------------------------------------------------------------------

generate_random_table <- function(nrow, ncol = 2, max_count = 5, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  matrix(sample(0:max_count, nrow * ncol, replace = TRUE), nrow = nrow)
}

generate_sparse_table <- function(nrow, ncol = 2, density = 0.5, max_count = 5, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  dat <- matrix(0, nrow = nrow, ncol = ncol)
  n_nonzero <- ceiling(nrow * ncol * density)
  positions <- sample(nrow * ncol, n_nonzero)
  dat[positions] <- sample(1:max_count, n_nonzero, replace = TRUE)
  dat
}

# ------------------------------------------------------------------------------
# Profiling functions
# ------------------------------------------------------------------------------

# Simple timing with call counts
profile_simple <- function(dat, reps = 1) {
  reset_counters()
  enable_counting()

  times <- numeric(reps)
  for (i in 1:reps) {
    if (i > 1) reset_counters()
    times[i] <- system.time(rx2(dat))["elapsed"]
  }

  disable_counting()

  list(
    mean_time = mean(times),
    sd_time = sd(times),
    call_counts = call_counts,
    table_dim = dim(dat),
    total_count = sum(dat)
  )
}

# Detailed Rprof profiling
profile_detailed <- function(dat, reps = 10, interval = 0.001) {
  tmp_file <- tempfile()

  Rprof(tmp_file, interval = interval)
  for (i in 1:reps) {
    rx2(dat)
  }
  Rprof(NULL)

  if (file.exists(tmp_file) && file.info(tmp_file)$size > 0) {
    prof_data <- summaryRprof(tmp_file)
    unlink(tmp_file)
    return(prof_data)
  } else {
    unlink(tmp_file)
    return(NULL)
  }
}

# ------------------------------------------------------------------------------
# Run profiling suite
# ------------------------------------------------------------------------------

cat("\n")
cat("================================================================================\n")
cat("                    PROFILING rx2.R - Fisher's Exact Test\n")
cat("================================================================================\n\n")

# Test cases of increasing complexity
test_cases <- list(
  list(name = "2x2 small", dat = matrix(c(3, 1, 1, 3), nrow = 2)),
  list(name = "3x2 small", dat = matrix(c(2, 1, 3, 4, 2, 1), nrow = 3)),
  list(name = "4x2 small", dat = matrix(c(2, 0, 1, 2, 0, 1, 2, 1), nrow = 4)),
  list(name = "5x2 small", dat = matrix(c(2, 1, 3, 0, 4, 1, 2, 0, 3, 1), nrow = 5)),
  list(name = "6x2 small", dat = matrix(c(1, 2, 0, 3, 1, 2, 2, 1, 3, 0, 2, 1), nrow = 6)),
  list(name = "4x2 medium", dat = generate_random_table(4, 2, max_count = 8, seed = 100)),
  list(name = "5x2 medium", dat = generate_random_table(5, 2, max_count = 8, seed = 101)),
  list(name = "6x2 medium", dat = generate_random_table(6, 2, max_count = 8, seed = 102)),
  list(name = "7x2 medium", dat = generate_random_table(7, 2, max_count = 6, seed = 103)),
  list(name = "8x2 medium", dat = generate_random_table(8, 2, max_count = 5, seed = 104))
)

# ------------------------------------------------------------------------------
# Part 1: Call counts and timing
# ------------------------------------------------------------------------------

cat("PART 1: Call Counts and Timing\n")
cat("--------------------------------------------------------------------------------\n")
cat(sprintf("%-15s %6s %8s %10s %10s %10s %12s\n",
            "Test Case", "Dim", "Total", "joemn", "joemx", "trv", "Time (ms)"))
cat("--------------------------------------------------------------------------------\n")

results <- list()
for (tc in test_cases) {
  prof <- profile_simple(tc$dat, reps = 3)
  results[[tc$name]] <- prof

  cat(sprintf("%-15s %dx%d %8d %10d %10d %10d %12.3f\n",
              tc$name,
              prof$table_dim[1], prof$table_dim[2],
              prof$total_count,
              prof$call_counts$joemn,
              prof$call_counts$joemx,
              prof$call_counts$trv,
              prof$mean_time * 1000))
}

# ------------------------------------------------------------------------------
# Part 2: Scaling analysis
# ------------------------------------------------------------------------------

cat("\n\nPART 2: Scaling Analysis (rows vs call counts)\n")
cat("--------------------------------------------------------------------------------\n")

scaling_data <- data.frame(
  rows = integer(),
  total_count = integer(),
  joemn_calls = integer(),
  joemx_calls = integer(),
  trv_calls = integer(),
  time_ms = numeric()
)

for (nrows in 2:10) {
  dat <- generate_random_table(nrows, 2, max_count = 5, seed = 200 + nrows)
  prof <- profile_simple(dat, reps = 3)

  scaling_data <- rbind(scaling_data, data.frame(
    rows = nrows,
    total_count = prof$total_count,
    joemn_calls = prof$call_counts$joemn,
    joemx_calls = prof$call_counts$joemx,
    trv_calls = prof$call_counts$trv,
    time_ms = prof$mean_time * 1000
  ))
}

print(scaling_data)

# ------------------------------------------------------------------------------
# Part 3: Detailed profiling on a representative case
# ------------------------------------------------------------------------------

cat("\n\nPART 3: Detailed Function-Level Profiling\n")
cat("--------------------------------------------------------------------------------\n")

# Use a medium-sized table that takes enough time to profile
profile_table <- generate_random_table(7, 2, max_count = 8, seed = 300)
cat(sprintf("Profiling table (%dx%d, total=%d):\n",
            nrow(profile_table), ncol(profile_table), sum(profile_table)))
print(profile_table)
cat("\n")

# Run detailed profiling
detailed_prof <- profile_detailed(profile_table, reps = 50, interval = 0.001)

if (!is.null(detailed_prof)) {
  cat("By total time (including calls to subfunctions):\n")
  print(head(detailed_prof$by.total, 15))

  cat("\nBy self time (excluding calls to subfunctions):\n")
  print(head(detailed_prof$by.self, 15))
} else {
  cat("Execution too fast for Rprof sampling. Using microbenchmark instead.\n")
}

# ------------------------------------------------------------------------------
# Part 4: Component timing (isolate joemn and joemx)
# ------------------------------------------------------------------------------

cat("\n\nPART 4: Component Timing Analysis\n")
cat("--------------------------------------------------------------------------------\n")

# Time just the joemx calls
time_joemx_only <- function(dat, reps = 100) {
  r <<- nrow(dat)
  R <<- apply(dat, 1, sum)
  C <- apply(dat, 2, sum)
  N <- sum(R)
  cns <<- sum(lgamma(R + 1)) + sum(lgamma(C + 1)) - lgamma(sum(dat) + 1)

  times <- numeric(reps)
  for (i in 1:reps) {
    mxp <<- 0
    times[i] <- system.time(joemx_orig(1, 1, 0, C[1], N, dat[, 1]))["elapsed"]
  }
  mean(times) * 1000
}

# Time just the joemn calls
time_joemn_only <- function(dat, reps = 100) {
  r <<- nrow(dat)
  R <<- apply(dat, 1, sum)
  C <- apply(dat, 2, sum)
  N <- sum(R)
  cns <<- sum(lgamma(R + 1)) + sum(lgamma(C + 1)) - lgamma(sum(dat) + 1)

  times <- numeric(reps)
  for (i in 1:reps) {
    mnp <<- 1
    times[i] <- system.time(joemn_orig(1, 1, R, C[1], N, dat[, 1], 0))["elapsed"]
  }
  mean(times) * 1000
}

cat(sprintf("%-15s %12s %12s %12s\n", "Test Case", "joemx (ms)", "joemn (ms)", "Full rx2 (ms)"))
cat("--------------------------------------------------------------------------------\n")

for (tc in test_cases[1:6]) {
  joemx_time <- time_joemx_only(tc$dat, reps = 50)
  joemn_time <- time_joemn_only(tc$dat, reps = 50)
  full_time <- mean(replicate(10, system.time(rx2(tc$dat))["elapsed"])) * 1000

  cat(sprintf("%-15s %12.4f %12.4f %12.4f\n",
              tc$name, joemx_time, joemn_time, full_time))
}

# ------------------------------------------------------------------------------
# Part 5: lgamma overhead analysis
# ------------------------------------------------------------------------------

cat("\n\nPART 5: lgamma Calculation Overhead\n")
cat("--------------------------------------------------------------------------------\n")

# Count lgamma calls in a typical run
lgamma_count <- 0
lgamma_orig <- base::lgamma
lgamma_counted <- function(x) {
  lgamma_count <<- lgamma_count + length(x)
  lgamma_orig(x)
}

# Temporarily replace lgamma
test_dat <- generate_random_table(5, 2, max_count = 5, seed = 400)
environment(joemn_orig)$lgamma <- lgamma_counted
environment(joemx_orig)$lgamma <- lgamma_counted
environment(trv_orig)$lgamma <- lgamma_counted

lgamma_count <- 0
rx2(test_dat)
cat(sprintf("Total lgamma evaluations for 5x2 table: %d\n", lgamma_count))

# Restore
environment(joemn_orig)$lgamma <- lgamma_orig
environment(joemx_orig)$lgamma <- lgamma_orig
environment(trv_orig)$lgamma <- lgamma_orig

# Time lgamma vs alternatives
cat("\nTiming lgamma operations (10000 calls):\n")
test_vec <- 1:10
cat(sprintf("  lgamma(vector):     %.4f ms\n",
            system.time(for(i in 1:10000) lgamma(test_vec))["elapsed"] * 1000))
cat(sprintf("  sum(lgamma(vec)):   %.4f ms\n",
            system.time(for(i in 1:10000) sum(lgamma(test_vec)))["elapsed"] * 1000))
cat(sprintf("  lfactorial(vector): %.4f ms\n",
            system.time(for(i in 1:10000) lfactorial(test_vec))["elapsed"] * 1000))

# ------------------------------------------------------------------------------
# Summary and Recommendations
# ------------------------------------------------------------------------------

cat("\n\n================================================================================\n")
cat("SUMMARY AND OBSERVATIONS\n")
cat("================================================================================\n\n")

cat("1. CALL COUNT PATTERNS:\n")
cat("   - joemn and joemx are called from within trv for pruning\n")
cat("   - Number of calls scales with table complexity\n")
cat("\n")

cat("2. SCALING BEHAVIOR:\n")
total_calls <- scaling_data$joemn_calls + scaling_data$joemx_calls + scaling_data$trv_calls
cat(sprintf("   - 2 rows: %d total calls\n", total_calls[1]))
cat(sprintf("   - 5 rows: %d total calls\n", total_calls[4]))
cat(sprintf("   - 10 rows: %d total calls\n", total_calls[9]))
cat("\n")

cat("3. POTENTIAL OPTIMIZATION TARGETS:\n")
cat("   - Global variable assignments (<<-) have overhead\n")
cat("   - Repeated lgamma calculations on same values\n")
cat("   - Recursive function call overhead in R\n")
cat("   - Object copying in recursive calls\n")
cat("\n")

cat("================================================================================\n")

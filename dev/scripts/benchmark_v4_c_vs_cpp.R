## benchmark_v4_c_vs_cpp.R
## Compare pure C (tree_v4_c) vs C++ (tree_memo_cpp) vs fisher.test
## across 5 size tiers: Small, Medium, Large, XL, XXL

library(microbenchmark)
library(fisherexacttestrx2)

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
  storage.mode(dat) <- "integer"
  dat
}

tiers <- list(
  Small  = list(rows = 3:4,  N = 10:15),
  Medium = list(rows = 4:5,  N = 20:30),
  Large  = list(rows = 5:6,  N = 30:50),
  XL     = list(rows = 6:7,  N = 50:80),
  XXL    = list(rows = 8:10, N = 80:150)
)

tables <- list()
for (tier in names(tiers)) {
  spec <- tiers[[tier]]
  tables[[tier]] <- list()
  attempts <- 0
  while (length(tables[[tier]]) < 10 && attempts < 100) {
    r <- sample(spec$rows, 1)
    N <- sample(spec$N, 1)
    dat <- generate_table(r, N)
    if (!is.null(dat)) {
      tables[[tier]][[length(tables[[tier]]) + 1]] <- dat
    }
    attempts <- attempts + 1
  }
}

cat("=== TABLE GENERATION ===\n")
for (tier in names(tiers)) {
  dims <- vapply(tables[[tier]], function(d)
    sprintf("%dx2 N=%d", nrow(d), sum(d)), character(1))
  cat(sprintf("  %-6s: %d tables (%s)\n", tier,
              length(tables[[tier]]),
              paste(dims, collapse = ", ")))
}

safe_fisher <- function(dat) {
  tryCatch(
    fisher.test(dat, workspace = 2e6)$p.value,
    error = function(e) NA_real_
  )
}

cat("\n=== CORRECTNESS CHECK ===\n")
max_diff_c <- 0
max_diff_cpp <- 0
max_diff_c_cpp <- 0
n_fisher_ok <- 0
for (tier in names(tiers)) {
  for (dat in tables[[tier]]) {
    p_c   <- tree_memo_c(dat)
    p_cpp <- tree_memo_cpp(dat)
    max_diff_c_cpp <- max(max_diff_c_cpp, abs(p_c - p_cpp))
    p_ref <- safe_fisher(dat)
    if (!is.na(p_ref)) {
      max_diff_c   <- max(max_diff_c,   abs(p_c   - p_ref))
      max_diff_cpp <- max(max_diff_cpp, abs(p_cpp - p_ref))
      n_fisher_ok <- n_fisher_ok + 1
    }
  }
}
cat(sprintf("  fisher.test succeeded: %d / 50\n", n_fisher_ok))
cat(sprintf("  Max |C   - fisher.test|: %.2e\n", max_diff_c))
cat(sprintf("  Max |C++ - fisher.test|: %.2e\n", max_diff_cpp))
cat(sprintf("  Max |C   - C++|:         %.2e\n", max_diff_c_cpp))

cat("\n=== BENCHMARK (30 iterations per tier) ===\n\n")

results <- data.frame(
  tier = character(),
  C_ms = numeric(),
  Cpp_ms = numeric(),
  fisher_ms = numeric(),
  C_vs_Cpp = numeric(),
  C_vs_fisher = numeric(),
  stringsAsFactors = FALSE
)

for (tier in names(tiers)) {
  tbl <- tables[[tier]]
  mb <- microbenchmark(
    C       = { for (d in tbl) tree_memo_c(d) },
    Cpp     = { for (d in tbl) tree_memo_cpp(d) },
    fisher  = { for (d in tbl) safe_fisher(d) },
    times = 30
  )

  med_c   <- median(mb$time[mb$expr == "C"])   / 1e6
  med_cpp <- median(mb$time[mb$expr == "Cpp"]) / 1e6
  med_f   <- median(mb$time[mb$expr == "fisher"]) / 1e6

  results <- rbind(results, data.frame(
    tier = tier,
    C_ms = med_c,
    Cpp_ms = med_cpp,
    fisher_ms = med_f,
    C_vs_Cpp = med_cpp / med_c,
    C_vs_fisher = med_f / med_c,
    stringsAsFactors = FALSE
  ))

  cat(sprintf("--- %s ---\n", tier))
  print(mb)
  cat("\n")
}

cat("=== SUMMARY (median ms per batch of 10 tables) ===\n\n")
cat(sprintf("%-6s  %8s  %8s  %8s  %8s  %8s\n",
            "Tier", "C (ms)", "C++ (ms)", "fisher",
            "C++/C", "fisher/C"))
cat(sprintf("%-6s  %8s  %8s  %8s  %8s  %8s\n",
            "------", "--------", "--------", "--------",
            "--------", "--------"))
for (i in seq_len(nrow(results))) {
  r <- results[i, ]
  cat(sprintf("%-6s  %8.3f  %8.3f  %8.3f  %8.2fx  %8.2fx\n",
              r$tier, r$C_ms, r$Cpp_ms, r$fisher_ms,
              r$C_vs_Cpp, r$C_vs_fisher))
}

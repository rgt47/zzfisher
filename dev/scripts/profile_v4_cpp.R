#!/usr/bin/env Rscript
# profile_v4_cpp.R
# Source-level profiling of tree_v4_opt.cpp via tree_memo_profile()
#
# Requires: PROFILE_V4 defined in src/Makevars, then
#   library(fisherexacttestrx2) to compile the instrumented build.

args <- commandArgs(trailingOnly = FALSE)
script_path <- sub("--file=", "",
                   args[grep("--file=", args)])
if (length(script_path) > 0) {
  pkg_root <- normalizePath(file.path(
    dirname(script_path), "../.."))
} else {
  pkg_root <- normalizePath(".")
}

library(fisherexacttestrx2)

if (!exists("tree_memo_profile")) {
  stop(
    "tree_memo_profile not found. ",
    "Enable PROFILE_V4 in src/Makevars and rebuild."
  )
}

generate_table <- function(r, N) {
  R <- pmax(round(runif(r) * N / r), 1L)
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
  storage.mode(dat) <- "integer"
  if (any(dat < 0)) return(NULL)
  dat
}

set.seed(42)

sizes <- list(
  Small  = list(rows = 3:4,  N = 10:20,  n = 10),
  Medium = list(rows = 4:5,  N = 20:40,  n = 10),
  Large  = list(rows = 5:7,  N = 30:60,  n = 8),
  XLarge = list(rows = 6:8,  N = 40:80,  n = 6),
  XXL    = list(rows = 8:10, N = 50:100, n = 4)
)

tables <- lapply(sizes, function(s) {
  out <- list()
  while (length(out) < s$n) {
    dat <- generate_table(sample(s$rows, 1), sample(s$N, 1))
    if (!is.null(dat)) out[[length(out) + 1]] <- dat
  }
  out
})

cat("=== CORRECTNESS CHECK ===\n\n")

all_ok <- TRUE
for (sz in names(tables)) {
  for (i in seq_along(tables[[sz]])) {
    dat <- tables[[sz]][[i]]
    ref <- fisher.test(dat)$p.value
    res <- tree_memo_profile(dat)
    diff <- abs(res$pvalue - ref)
    if (diff > 1e-10) {
      cat(sprintf(
        "  FAIL: %s table %d: v4=%.12e ref=%.12e diff=%.2e\n",
        sz, i, res$pvalue, ref, diff
      ))
      all_ok <- FALSE
    }
  }
}
if (all_ok) cat("  All tables PASS (|diff| < 1e-10)\n")
cat("\n")

cat("=== PROFILING RESULTS ===\n\n")

counter_names <- c(
  "wall_total", "time_traverse", "time_find_max", "time_find_min",
  "calls_traverse", "calls_find_max", "calls_find_min",
  "calls_compute_prob",
  "cache_hits_max", "cache_hits_min",
  "cache_misses_max", "cache_misses_min",
  "nodes_pruned_suffix", "nodes_pruned_max", "nodes_pruned_min",
  "memo_max_size", "memo_min_size"
)

for (sz in names(tables)) {
  tbl_list <- tables[[sz]]
  nrows_range <- range(vapply(tbl_list, nrow, integer(1)))
  N_range <- range(vapply(tbl_list, sum, integer(1)))

  cat(sprintf(
    "--- %s (%d-%d rows, N=%d-%d, %d tables) ---\n",
    sz, nrows_range[1], nrows_range[2],
    N_range[1], N_range[2], length(tbl_list)
  ))

  results <- lapply(tbl_list, function(dat) {
    ft_time <- system.time(fisher.test(dat))[["elapsed"]]
    res <- tree_memo_profile(dat)
    res$fisher_time <- ft_time
    res$nrow <- nrow(dat)
    res$N <- sum(dat)
    res
  })

  agg <- list()
  for (nm in counter_names) {
    agg[[nm]] <- mean(vapply(results, function(r) r[[nm]],
                             numeric(1)))
  }
  agg$fisher_time <- mean(vapply(results, function(r) r$fisher_time,
                                 numeric(1)))

  cat(sprintf("\n  Wall time (v4):       %10.6f s\n",
              agg$wall_total))
  cat(sprintf("  Wall time (fisher):   %10.6f s\n",
              agg$fisher_time))
  if (agg$fisher_time > 0) {
    cat(sprintf("  Ratio v4/fisher:      %10.2fx\n",
                agg$wall_total / agg$fisher_time))
  }

  cat("\n  --- Time breakdown ---\n")
  t_total <- agg$time_traverse
  if (t_total > 0) {
    t_max_pct <- 100 * agg$time_find_max / t_total
    t_min_pct <- 100 * agg$time_find_min / t_total
    t_other_pct <- 100 - t_max_pct - t_min_pct
    cat(sprintf("  traverse total:       %10.6f s (100%%)\n",
                t_total))
    cat(sprintf("    find_max:           %10.6f s (%5.1f%%)\n",
                agg$time_find_max, t_max_pct))
    cat(sprintf("    find_min:           %10.6f s (%5.1f%%)\n",
                agg$time_find_min, t_min_pct))
    cat(sprintf("    other (traverse):   %10.6f s (%5.1f%%)\n",
                t_total - agg$time_find_max - agg$time_find_min,
                t_other_pct))
  }

  cat("\n  --- Call counts ---\n")
  cat(sprintf("  traverse:        %12.0f\n",
              agg$calls_traverse))
  cat(sprintf("  find_max:        %12.0f\n",
              agg$calls_find_max))
  cat(sprintf("  find_min:        %12.0f\n",
              agg$calls_find_min))
  cat(sprintf("  compute_prob:    %12.0f\n",
              agg$calls_compute_prob))

  cat("\n  --- Cache performance ---\n")
  tot_max <- agg$cache_hits_max + agg$cache_misses_max
  tot_min <- agg$cache_hits_min + agg$cache_misses_min
  cat(sprintf("  find_max hits/miss:  %8.0f / %8.0f",
              agg$cache_hits_max, agg$cache_misses_max))
  if (tot_max > 0) {
    cat(sprintf("  (hit rate: %5.1f%%)",
                100 * agg$cache_hits_max / tot_max))
  }
  cat("\n")
  cat(sprintf("  find_min hits/miss:  %8.0f / %8.0f",
              agg$cache_hits_min, agg$cache_misses_min))
  if (tot_min > 0) {
    cat(sprintf("  (hit rate: %5.1f%%)",
                100 * agg$cache_hits_min / tot_min))
  }
  cat("\n")
  cat(sprintf("  memo_max entries:    %8.0f\n",
              agg$memo_max_size))
  cat(sprintf("  memo_min entries:    %8.0f\n",
              agg$memo_min_size))

  cat("\n  --- Pruning effectiveness ---\n")
  cat(sprintf("  suffix_max pruned:   %12.0f\n",
              agg$nodes_pruned_suffix))
  cat(sprintf("  find_max pruned:     %12.0f\n",
              agg$nodes_pruned_max))
  cat(sprintf("  find_min pruned:     %12.0f\n",
              agg$nodes_pruned_min))
  total_pruned <- agg$nodes_pruned_suffix +
    agg$nodes_pruned_max + agg$nodes_pruned_min
  if (total_pruned > 0) {
    cat(sprintf("  total pruned:        %12.0f\n",
                total_pruned))
    cat(sprintf("    %% by suffix_max:   %10.1f%%\n",
                100 * agg$nodes_pruned_suffix / total_pruned))
    cat(sprintf("    %% by find_max:     %10.1f%%\n",
                100 * agg$nodes_pruned_max / total_pruned))
    cat(sprintf("    %% by find_min:     %10.1f%%\n",
                100 * agg$nodes_pruned_min / total_pruned))
  }

  cat("\n")
}

cat("=== PER-TABLE DETAIL (XLarge + XXL) ===\n\n")

for (sz in c("XLarge", "XXL")) {
  tbl_list <- tables[[sz]]
  cat(sprintf("--- %s ---\n", sz))
  cat(sprintf(
    "  %4s %4s %10s %10s %10s %10s %10s %8s %8s\n",
    "rows", "N", "wall_s", "find_max%",
    "find_min%", "trav_calls", "cp_calls",
    "max_hit%", "min_hit%"
  ))

  for (i in seq_along(tbl_list)) {
    dat <- tbl_list[[i]]
    res <- tree_memo_profile(dat)
    tt <- res$time_traverse
    max_pct <- if (tt > 0) 100 * res$time_find_max / tt else 0
    min_pct <- if (tt > 0) 100 * res$time_find_min / tt else 0
    tot_max <- res$cache_hits_max + res$cache_misses_max
    tot_min <- res$cache_hits_min + res$cache_misses_min
    hit_max <- if (tot_max > 0) 100 * res$cache_hits_max / tot_max
               else 0
    hit_min <- if (tot_min > 0) 100 * res$cache_hits_min / tot_min
               else 0

    cat(sprintf(
      "  %4d %4d %10.6f %9.1f%% %9.1f%% %10.0f %10.0f %7.1f%% %7.1f%%\n",
      nrow(dat), sum(dat), res$wall_total,
      max_pct, min_pct,
      res$calls_traverse, res$calls_compute_prob,
      hit_max, hit_min
    ))
  }
  cat("\n")
}

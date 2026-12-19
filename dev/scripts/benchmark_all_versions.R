# benchmark_all_versions.R
# Compare all R and C++ implementations vs fisher.test

library(microbenchmark)

args <- commandArgs(trailingOnly = FALSE)
script_path <- sub("--file=", "",
                   args[grep("--file=", args)])
if (length(script_path) > 0) {
  pkg_root <- normalizePath(file.path(
    dirname(script_path), "../.."))
} else {
  pkg_root <- normalizePath(".")
}

archive_dir <- file.path(pkg_root, "archive", "R")
for (f in c(
  "tree_base.R", "tree_symm.R", "tree_closure.R",
  "tree_exp_gauss.R", "tree_exp_prefix.R", "tree_exp_rowsort.R",
  "net_exp_cache.R", "net_exp_rowcache.R"
)) {
  source(file.path(archive_dir, f))
}

library(fisherexacttestrx2)

fns <- list(
  rx2        = rx2,
  rx2_v2     = rx2_v2,
  rx2_v3     = rx2_v3,
  tree_memo  = tree_memo,
  rx2_exp1   = rx2_exp1,
  rx2_exp2   = rx2_exp2,
  rx2_exp3   = rx2_exp3,
  rx2_exp4   = rx2_exp4,
  rx2_exp34  = rx2_exp34,
  # rx2_v3_cpp and rx2_v3_opt archived (C++ sources moved)
  tree_memo_cpp  = tree_memo_cpp,
  fisher.test = function(dat) fisher.test(dat)$p.value
)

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
  small  = list(rows = 3:4,  N = 10:15,  n = 20),
  medium = list(rows = 4:5,  N = 20:30,  n = 20),
  large  = list(rows = 5:7,  N = 30:50,  n = 15)
)

tables <- lapply(sizes, function(s) {
  out <- list()
  while (length(out) < s$n) {
    dat <- generate_table(sample(s$rows, 1), sample(s$N, 1))
    if (!is.null(dat)) out[[length(out) + 1]] <- dat
  }
  out
})

cat("=== CORRECTNESS CHECK ===\n")
ref_pvals <- lapply(tables, function(tbl_list) {
  vapply(tbl_list, function(d) fisher.test(d)$p.value, numeric(1))
})

all_ok <- TRUE
for (fn_name in names(fns)) {
  if (fn_name == "fisher.test") next
  max_diff <- 0
  for (sz in names(tables)) {
    for (i in seq_along(tables[[sz]])) {
      p <- tryCatch(
        fns[[fn_name]](tables[[sz]][[i]]),
        error = function(e) NA_real_
      )
      if (is.na(p)) {
        cat(sprintf("  ERROR: %s failed on %s table %d\n",
                    fn_name, sz, i))
        all_ok <- FALSE
        next
      }
      max_diff <- max(max_diff, abs(p - ref_pvals[[sz]][i]))
    }
  }
  status <- if (max_diff < 1e-10) "PASS" else "FAIL"
  if (status == "FAIL") all_ok <- FALSE
  cat(sprintf("  %-12s max|diff| = %.2e  [%s]\n",
              fn_name, max_diff, status))
}
cat("\n")

cat("=== BENCHMARK ===\n\n")

n_times <- 30

results <- list()

for (sz in names(tables)) {
  tbl_list <- tables[[sz]]
  cat(sprintf("--- %s tables (%d-%d rows, N=%d-%d) ---\n",
              sz,
              min(sizes[[sz]]$rows), max(sizes[[sz]]$rows),
              min(sizes[[sz]]$N),    max(sizes[[sz]]$N)))

  bench_calls <- lapply(names(fns), function(fn_name) {
    bquote(for (d in tbl_list) (.(fns[[fn_name]]))(d))
  })
  names(bench_calls) <- names(fns)

  mb <- microbenchmark(list = bench_calls, times = n_times)
  print(mb, unit = "ms", signif = 3)
  cat("\n")

  med <- aggregate(time ~ expr, data = as.data.frame(mb),
                   FUN = median)
  med$ms <- med$time / 1e6
  results[[sz]] <- med
}

cat("=== SUMMARY: median ms per batch ===\n\n")

summary_df <- do.call(data.frame, c(
  list(version = results[[1]]$expr),
  lapply(names(results), function(sz) {
    setNames(data.frame(results[[sz]]$ms), sz)
  })
))

ref_row <- summary_df$version == "fisher.test"
for (sz in names(results)) {
  ratio_col <- paste0(sz, "_x")
  summary_df[[ratio_col]] <- round(
    summary_df[[sz]] / summary_df[[sz]][ref_row], 2
  )
}

print(summary_df, digits = 3, row.names = FALSE)
cat("\n_x columns: time relative to fisher.test",
    "(< 1 = faster, > 1 = slower)\n")

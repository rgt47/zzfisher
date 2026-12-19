# verify_rx2_exactness.R
#
# The exactness record for the two-column specialization
# .rx2_net_sweep_cpp, against fisher.test (FEXACT) as oracle, over
# a table set spanning m = 2 to 10 and deliberately including the
# three awkward families: tied row margins, which maximize class
# aggregation; degenerate and boundary tables; and sparse tables
# large enough to exhaust FEXACT's default workspace, where the
# oracle itself must be coaxed into answering.
#
# A companion gate, verify_net_sweep.R, exercises the same kernel
# against both fisher.test and the tree kernel but reports only to
# the console. This script exists so that the exactness figure
# quoted in the manuscripts is read from a file at knit time
# rather than transcribed.
#
# Usage (an installed build is preferred but not required, since
# correctness does not depend on optimization level):
#   FISHER_O2_LIB=<libdir> Rscript \
#     analysis/scripts/verify_rx2_exactness.R
#
# Output: analysis/data/derived_data/rx2_exactness.csv

o2_lib <- Sys.getenv("FISHER_O2_LIB")
if (nzchar(o2_lib)) {
  library(fisherexacttestrx2, lib.loc = o2_lib)
} else {
  suppressMessages(pkgload::load_all(".", quiet = TRUE))
}
ns <- asNamespace("fisherexacttestrx2")
sweep_k <- get(".rx2_net_sweep_cpp", ns)

set.seed(20260810)
out_dir <- "analysis/data/derived_data"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# fisher.test with escalating workspace, recording what it needed.
oracle <- function(y) {
  for (ws in c(2e5, 2e6, 2e7, 2e8)) {
    p <- tryCatch(fisher.test(y, workspace = ws)$p.value,
                  error = function(e) NULL)
    if (!is.null(p)) return(list(p = p, ws = ws))
  }
  list(p = NA_real_, ws = NA_real_)
}

rows <- list()
add_case <- function(y, family) {
  if (nrow(y) < 2) return(invisible(NULL))
  if (any(rowSums(y) == 0)) return(invisible(NULL))
  if (any(colSums(y) == 0)) return(invisible(NULL))
  storage.mode(y) <- "integer"
  o <- oracle(y)
  if (is.na(o$p)) return(invisible(NULL))
  p_sw <- sweep_k(y)
  rows[[length(rows) + 1L]] <<- data.frame(
    family = family, m = nrow(y), n = sum(y),
    max_margin = max(rowSums(y)),
    tied = as.integer(anyDuplicated(rowSums(y)) > 0),
    p_sweep = p_sw, p_fisher = o$p,
    abs_diff = abs(p_sw - o$p),
    workspace = o$ws)
  invisible(NULL)
}

# Family 1: random tables over a grid of shapes and margin scales.
for (m in 2:10) {
  for (max_marg in c(3, 6, 10)) {
    for (rep in 1:13) {
      r <- sample.int(max_marg, m, replace = TRUE)
      y <- vapply(r, function(ri) sample.int(ri + 1L, 1L) - 1L,
                  integer(1))
      add_case(cbind(y, r - y), "random")
    }
  }
}

# Family 2: tied row margins, which maximize class aggregation.
for (m in 2:10) {
  for (v in c(2, 4, 6)) {
    r <- rep(v, m)
    y <- vapply(r, function(ri) sample.int(ri + 1L, 1L) - 1L,
                integer(1))
    add_case(cbind(y, r - y), "tied")
  }
}

# Family 3: degenerate and boundary tables.
deg <- list(
  cbind(c(0, 3), c(4, 0)),
  cbind(c(5, 0, 2), c(0, 4, 3)),
  cbind(c(1, 1, 1, 1), c(1, 1, 1, 1)),
  cbind(c(0, 0, 5), c(3, 3, 0)),
  cbind(c(10, 1), c(1, 10)),
  cbind(c(2, 2, 2, 2, 2), c(0, 0, 0, 0, 10)),
  cbind(c(7, 0), c(0, 7)),
  cbind(c(1, 9, 1), c(9, 1, 9)),
  cbind(c(3, 3, 3), c(3, 3, 3)),
  cbind(c(0, 1, 2, 3), c(3, 2, 1, 0)),
  cbind(c(6, 6), c(1, 1)),
  cbind(c(1, 1, 20), c(20, 1, 1)))
for (y in deg) add_case(y, "degenerate")

# Family 4: sparse tables large enough to stress the oracle's
# workspace.
for (m in c(8, 9, 10)) {
  for (scale in c(20, 40)) {
    for (rep in 1:3) {
      r <- sample.int(scale, m, replace = TRUE) + 5L
      y <- vapply(r, function(ri) rbinom(1L, ri, 0.15), integer(1))
      add_case(cbind(y, r - y), "sparse")
    }
  }
}

res <- do.call(rbind, rows)
write.csv(res, file.path(out_dir, "rx2_exactness.csv"),
          row.names = FALSE)

cat("\n===== TWO-COLUMN EXACTNESS RECORD =====\n")
cat(sprintf("tables: %d   m from %d to %d   n up to %d\n",
            nrow(res), min(res$m), max(res$m), max(res$n)))
by_fam <- table(res$family)
for (f in names(by_fam))
  cat(sprintf("  %-11s %3d\n", f, by_fam[[f]]))
cat(sprintf("tables with tied row margins: %d\n", sum(res$tied)))
cat(sprintf("tables needing enlarged workspace: %d\n",
            sum(res$workspace > 2e5)))
cat(sprintf("maximum absolute discrepancy: %.2e\n",
            max(res$abs_diff)))
cat(sprintf("\nWrote rx2_exactness.csv to %s\n", out_dir))

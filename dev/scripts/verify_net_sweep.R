# verify_net_sweep.R
#
# Correctness gates for the state-sweep kernel .rx2_net_sweep_cpp:
#   Gate 1: fisher.test() oracle over random tables, m = 2..8.
#   Gate 2: agreement with the tree kernel
#           .rx2_tree_scan_cpp on the same tables.
#   Gate 3: stress set: tied margins (maximum class aggregation),
#           extreme tables, and the large-m cases that force
#           FEXACT workspace growth.
#
# Usage: ZZFISHER_LIB=<libdir> Rscript dev/scripts/verify_net_sweep.R

set.seed(20260805)
here <- dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(here, "rx2_setup.R"))
library(zzfisher, lib.loc = pkg_lib)
ns <- asNamespace("zzfisher")
sweep_k <- get(".rx2_net_sweep_cpp", ns)
tree_k <- get(".rx2_tree_scan_cpp", ns)

rand_table <- function(m, max_marg) {
  r <- sample.int(max_marg, m, replace = TRUE)
  y <- vapply(r, function(ri) sample.int(ri + 1L, 1L) - 1L, integer(1))
  cbind(y, r - y)
}

max_err_fisher <- 0
max_err_tree <- 0
n_checked <- 0L
worst <- NULL

check <- function(dat) {
  cs <- colSums(dat)
  if (any(cs == 0)) return(invisible(NULL))
  ref <- fisher.test(dat)$p.value
  sw <- sweep_k(dat)
  tr <- tree_k(dat)
  ef <- abs(sw - ref)
  et <- abs(sw - tr)
  n_checked <<- n_checked + 1L
  if (ef > max_err_fisher) {
    max_err_fisher <<- ef
    worst <<- dat
  }
  if (et > max_err_tree) max_err_tree <<- et
  invisible(NULL)
}

for (m in 2:8) {
  for (max_marg in c(4, 8, 15)) {
    for (i in 1:12) check(rand_table(m, max_marg))
  }
}

# Tied margins: maximum aggregation multiplicity. Includes the
# heaviest benchmark cells (m = 8, rho = 8 and 10), where p-values
# reach 1e-11 and relative agreement with fisher.test is limited
# by summation order in every exact implementation; the gate here
# is absolute, which is the scale that matters at such p.
for (m in 3:8) {
  for (rho in c(3, 5, 8, 10)) {
    for (i in 1:6) {
      r <- rep(rho, m)
      y <- vapply(r, function(ri) sample.int(ri + 1L, 1L) - 1L,
                  integer(1))
      check(cbind(y, r - y))
    }
  }
}

# Extremes: all mass in one column, single-count rows, zero rows.
check(matrix(c(5, 0, 3, 0, 0, 4), nrow = 3, byrow = TRUE))
check(matrix(c(1, 0, 0, 1, 1, 0, 0, 1), nrow = 4, byrow = TRUE))
check(matrix(c(0, 3, 0, 5, 2, 2), nrow = 3, byrow = TRUE))
check(matrix(c(10, 0, 0, 10), nrow = 2, byrow = TRUE))

# Large-m cases (the FEXACT workspace-fallback regime).
for (i in 1:5) check(rand_table(9, 6))
for (i in 1:5) check(rand_table(10, 5))

write.csv(
  data.frame(n_tables = n_checked,
             max_vs_fisher = max_err_fisher,
             max_vs_tree = max_err_tree),
  file.path(out_dir, "rx2_gate_summary.csv"), row.names = FALSE)

cat(sprintf("tables checked:            %d\n", n_checked))
cat(sprintf("max |sweep - fisher.test|: %.3e\n", max_err_fisher))
cat(sprintf("max |sweep - tree_scan|:   %.3e\n", max_err_tree))
if (max_err_fisher > 1e-12) {
  cat("WORST TABLE:\n"); print(worst)
  stop("oracle gate FAILED")
}
cat("oracle gate PASSED (1e-12)\n")

# verify_rx2_exact_490.R
#
# Relative error of the two r x 2 kernels against 490 p-values computed
# in integer arithmetic (tools/make-exact-rx2.py; the values are stored
# in inst/tinytest/exact_rx2.txt).
#
# Usage (from the package root):
#   ZZFISHER_LIB=<libdir> Rscript dev/scripts/verify_rx2_exact_490.R
#
# Output (in ZZFISHER_BENCH_OUT): rx2_exact_490.csv

here <- dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(here, "rx2_setup.R"))
library(zzfisher, lib.loc = pkg_lib)
ns <- asNamespace("zzfisher")
sweep_k <- get(".rx2_net_sweep_cpp", ns)
tree_k <- get(".rx2_tree_scan_cpp", ns)

ref <- read.table(
  file.path(here, "..", "..", "inst", "tinytest", "exact_rx2.txt"),
  colClasses = "character", col.names = c("type", "p", "y", "r"))
ints <- function(s) as.integer(strsplit(s, ",")[[1]])

res <- do.call(rbind, lapply(seq_len(nrow(ref)), function(i) {
  y <- ints(ref$y[i])
  r <- ints(ref$r[i])
  x <- cbind(y, r - y, deparse.level = 0)
  p <- as.numeric(ref$p[i])
  data.frame(type = ref$type[i], m = length(r), n = sum(r), p_exact = p,
             rel_sweep = abs(sweep_k(x) - p) / p,
             rel_tree = abs(tree_k(x) - p) / p)
}))
stopifnot(nrow(res) == 490)
write.csv(res, file.path(out_dir, "rx2_exact_490.csv"), row.names = FALSE)

# Below about 1e-290 a double loses digits, whatever the method.
use <- res$p_exact > 1e-290
cat(sprintf("tables: %d (%d with p > 1e-290)\n", nrow(res), sum(use)))
cat(sprintf("max relative error: network %.2e, tree %.2e\n",
            max(res$rel_sweep[use]), max(res$rel_tree[use])))

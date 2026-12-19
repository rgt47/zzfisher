# verify_rxc.R
#
# Correctness gate for the r x c kernel .rxc_tree_memo_cpp against
# fisher.test() (FEXACT) over random tables: m = 2..5, c = 3..4,
# mixed densities, plus degenerate shapes. The gate is absolute at
# 1e-10; discrepancies at that scale are floating-point summation
# order, not enumeration defects.
#
# A second gate checks small p-values by relative error against a
# log-space brute-force enumeration of 3 x 3 reference sets
# (diag(k, 3), p from about 1e-4 to 1e-33). The kernels accumulate
# the significance mass directly since commit ad0d420; the earlier
# 1 - mass(U) ledger lost all relative accuracy below about 1e-13.
#
# Revised 2026-11-26: the second-generation tree kernel
# (.rxc_tree_dp_cpp, as it now stands) is checked on the same tables,
# in a new column max_dp_vs_fisher.
#
# Usage: Rscript analysis/scripts/verify_rxc.R
#   (set FISHER_O2_LIB to use an R CMD INSTALL library instead of
#   pkgload::load_all())
#
# Output: analysis/data/derived_data/rxc_exactness.csv,
#         analysis/data/derived_data/rxc_small_p.csv

set.seed(20260807)
o2_lib <- Sys.getenv("FISHER_O2_LIB")
if (nzchar(o2_lib)) {
  library(fisherexacttestrx2, lib.loc = o2_lib)
  ns <- asNamespace("fisherexacttestrx2")
  .rxc_tree_memo_cpp <- get(".rxc_tree_memo_cpp", ns)
  .rxc_net_sweep_cpp <- get(".rxc_net_sweep_cpp", ns)
  .rxc_tree_dp_cpp <- get(".rxc_tree_dp_cpp", ns)
} else {
  suppressMessages(pkgload::load_all(".", quiet = TRUE))
}

rand_rxc <- function(m, c, rho) {
  y <- matrix(0L, m, c)
  for (i in 1:m) {
    draw <- sample.int(c, rho, replace = TRUE)
    for (j in 1:c) y[i, j] <- sum(draw == j)
  }
  y
}

n_checked <- 0L
max_err <- 0
worst <- NULL

max_err_fused <- 0
max_err_dp <- 0

check <- function(dat) {
  if (any(colSums(dat) == 0) || any(rowSums(dat) == 0)) {
    return(invisible(NULL))
  }
  ref <- fisher.test(dat, workspace = 2e7)$p.value
  got <- .rxc_tree_memo_cpp(dat)
  err <- abs(got - ref)
  err_f <- abs(.rxc_net_sweep_cpp(dat) - ref)
  d <- dat
  storage.mode(d) <- "integer"
  err_d <- abs(.rxc_tree_dp_cpp(d) - ref)
  if (err_d > max_err_dp) max_err_dp <<- err_d
  n_checked <<- n_checked + 1L
  if (err > max_err) { max_err <<- err; worst <<- dat }
  if (err_f > max_err_fused) max_err_fused <<- err_f
  invisible(NULL)
}

for (m in 2:5) {
  for (cc in 3:4) {
    for (rho in c(2, 4, 6)) {
      for (rep in 1:8) check(rand_rxc(m, cc, rho))
    }
  }
}

# Degenerate and structured cases.
check(matrix(c(5, 0, 0, 0, 5, 0, 0, 0, 5), nrow = 3))
check(matrix(c(1, 1, 1, 1, 1, 1, 1, 1, 1), nrow = 3))
check(matrix(c(0, 2, 3, 4, 0, 1, 2, 0, 3), nrow = 3))
check(matrix(c(6, 0, 1, 0, 4, 2, 1, 1, 3, 0, 0, 2), nrow = 3))

cat(sprintf("tables checked:          %d\n", n_checked))
out_dir <- "analysis/data/derived_data"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
write.csv(
  data.frame(n_tables = n_checked,
             max_vs_fisher = max_err,
             max_fused_vs_fisher = max_err_fused,
             max_dp_vs_fisher = max_err_dp),
  file.path(out_dir, "rxc_exactness.csv"), row.names = FALSE)

# Small-p gate: relative error against log-space brute force.
brute_3x3 <- function(y, tol = 3.45254e-7) {
  r <- rowSums(y); cc <- colSums(y); n <- sum(y)
  g <- expand.grid(a = 0:r[1], b = 0:r[1], d = 0:r[2], e = 0:r[2])
  g <- g[g$a + g$b <= r[1] & g$d + g$e <= r[2], ]
  z13 <- r[1] - g$a - g$b
  z23 <- r[2] - g$d - g$e
  z31 <- cc[1] - g$a - g$d
  z32 <- cc[2] - g$b - g$e
  z33 <- cc[3] - z13 - z23
  ok <- z31 >= 0 & z32 >= 0 & z33 >= 0
  z <- cbind(as.matrix(g[ok, ]), z13[ok], z23[ok], z31[ok], z32[ok],
             z33[ok])
  k <- sum(lfactorial(r)) + sum(lfactorial(cc)) - lfactorial(n)
  lp <- k - rowSums(lfactorial(z))
  lobs <- k - sum(lfactorial(y))
  ls <- sort(lp[!(exp(lp) - exp(lobs) > exp(lobs) * tol)])
  mx <- max(ls)
  exp(mx) * sum(exp(ls - mx))
}
small_p <- do.call(rbind, lapply(c(4, 8, 12, 16, 20, 25), function(k) {
  y <- diag(k, 3)
  ref <- brute_3x3(y)
  data.frame(table = sprintf("diag(%d, 3)", k), p_brute = ref,
             rel_tree = abs(.rxc_tree_memo_cpp(y) / ref - 1),
             rel_sweep = abs(.rxc_net_sweep_cpp(y) / ref - 1),
             rel_fisher = abs(fisher.test(y)$p.value / ref - 1))
}))
write.csv(small_p, file.path(out_dir, "rxc_small_p.csv"),
          row.names = FALSE)
print(small_p, digits = 3)
if (max(small_p$rel_tree, small_p$rel_sweep) > 1e-10) {
  stop("small-p relative gate FAILED")
}

# Classical suite (Mehta and Patel 1983, Table 1): deviation from
# raw FEXACT. The sweep runs on all six problems; the enumeration
# on mp1 to mp3 only, since mp4 alone takes 20 s or more.
mp <- list(
  mp1 = matrix(c(1,1,1,0,0,0,1,3,3, 4,4,4,4,4,4,4,1,1),
               nrow = 2, byrow = TRUE),
  mp2 = matrix(c(2,0,1,2,6, 1,3,1,1,1, 1,0,3,1,0, 1,2,1,2,0),
               nrow = 4, byrow = TRUE),
  mp3 = matrix(c(2,0,1,2,6,5, 1,3,1,1,1,2, 1,0,3,1,0,0,
                 1,2,1,2,0,0), nrow = 4, byrow = TRUE),
  mp4 = matrix(c(1,1,1,0,0,0,1,2,4, 4,4,4,5,5,5,6,5,0,
                 1,1,1,0,0,0,1,2,4), nrow = 3, byrow = TRUE),
  mp5 = matrix(c(1,2,2,1,1,0, 2,0,0,2,3,0, 0,1,1,1,2,7,
                 1,1,2,0,0,0, 0,1,1,1,1,0), nrow = 5, byrow = TRUE),
  mp6 = matrix(c(1,2,2,1,1,0,1, 2,0,0,2,3,0,0, 0,1,1,1,2,7,3,
                 1,1,2,0,0,0,1, 0,1,1,1,1,0,0),
               nrow = 5, byrow = TRUE)
)
suite <- do.call(rbind, lapply(names(mp), function(nm) {
  y <- mp[[nm]]
  storage.mode(y) <- "integer"
  p_fx <- .Call(stats:::C_Fexact, y, c(-1, 100, 0), 2e7, 30L)
  p_tree <- if (nm %in% c("mp1", "mp2", "mp3")) {
    .rxc_tree_memo_cpp(y)
  } else NA_real_
  data.frame(problem = nm, p_fexact = p_fx,
             rel_tree = abs(p_tree / p_fx - 1),
             rel_sweep = abs(.rxc_net_sweep_cpp(y) / p_fx - 1))
}))
write.csv(suite, file.path(out_dir, "rxc_suite_exactness.csv"),
          row.names = FALSE)
print(suite, digits = 3)

cat(sprintf("max |rxc - fisher.test|: %.3e\n", max_err))
cat(sprintf("max |fused - fisher.test|: %.3e\n", max_err_fused))
if (max_err_fused > 1e-10) stop("fused kernel gate FAILED")
if (max_err > 1e-10) {
  cat("WORST TABLE:\n"); print(worst)
  stop("rxc oracle gate FAILED")
}
cat("rxc oracle gate PASSED (1e-10)\n")

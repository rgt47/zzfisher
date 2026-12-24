# verify_rx2_exact_rational.R
#
# Settles which routine is closer to the true p-value on the sparse
# tables where the specialization and fisher.test (FEXACT) differ
# most in verify_rx2_exactness.R. The reference is an exact rational
# p-value from rx2_exact_rational.py (integer arithmetic, no
# rounding), printed to 25 significant digits.
#
# The script replays the draw sequence of verify_rx2_exactness.R
# (seed 20260810; the oracle and kernel calls there consume no
# random numbers) and keeps the sparse-family tables whose recorded
# |sweep - fisher.test| exceeds 5e-13.
#
# Usage (from the package root; needs python3 on the PATH):
#   ZZFISHER_LIB=<libdir> Rscript dev/scripts/verify_rx2_exact_rational.R
#
# Output (in ZZFISHER_BENCH_OUT): rx2_exact_rational.csv

here <- dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(here, "rx2_setup.R"))
library(zzfisher, lib.loc = pkg_lib)
ns <- asNamespace("zzfisher")
sweep_k <- get(".rx2_net_sweep_cpp", ns)
tree_k <- get(".rx2_tree_scan_cpp", ns)

dd <- out_dir
exa_file <- file.path(dd, "rx2_exactness.csv")
if (!file.exists(exa_file)) stop("Run verify_rx2_exactness.R first")
exa <- read.csv(exa_file)

set.seed(20260810)
tabs <- list()
add_case <- function(y, family) {
  if (nrow(y) < 2) return(invisible(NULL))
  if (any(rowSums(y) == 0)) return(invisible(NULL))
  if (any(colSums(y) == 0)) return(invisible(NULL))
  tabs[[length(tabs) + 1L]] <<- list(y = y, family = family)
}
for (m in 2:10) for (max_marg in c(3, 6, 10)) for (rep in 1:13) {
  r <- sample.int(max_marg, m, replace = TRUE)
  y <- vapply(r, function(ri) sample.int(ri + 1L, 1L) - 1L,
              integer(1))
  add_case(cbind(y, r - y), "random")
}
for (m in 2:10) for (v in c(2, 4, 6)) {
  r <- rep(v, m)
  y <- vapply(r, function(ri) sample.int(ri + 1L, 1L) - 1L,
              integer(1))
  add_case(cbind(y, r - y), "tied")
}
for (m in c(8, 9, 10)) for (scale in c(20, 40)) for (rep in 1:3) {
  r <- sample.int(scale, m, replace = TRUE) + 5L
  y <- vapply(r, function(ri) rbinom(1L, ri, 0.15), integer(1))
  add_case(cbind(y, r - y), "sparse")
}

sp <- Filter(function(t) t$family == "sparse", tabs)
ex_sp <- exa[exa$family == "sparse", ]
stopifnot(length(sp) == nrow(ex_sp),
          all(vapply(sp, function(t) sum(t$y), 0) == ex_sp$n))
keep <- which(ex_sp$abs_diff > 5e-13)

oracle <- function(y) {
  for (ws in c(2e5, 2e6, 2e7, 2e8)) {
    p <- tryCatch(fisher.test(y, workspace = ws)$p.value,
                  error = function(e) NULL)
    if (!is.null(p)) return(p)
  }
  NA_real_
}

py <- file.path(here, "rx2_exact_rational.py")
exact_rational <- function(ys, tol = 3.45254e-7) {
  inp <- tempfile(fileext = ".txt")
  on.exit(unlink(inp))
  writeLines(vapply(ys, function(y)
    paste(paste(rowSums(y), collapse = " "),
          paste(y[, 1], collapse = " "), sep = ";"), ""), inp)
  out <- system2("python3", c("-I", py, format(tol)),
                 stdin = inp, stdout = TRUE)
  stopifnot(length(out) == length(ys))
  out
}

# The oracle must reproduce fisher.test where FEXACT is accurate.
chk <- list(cbind(c(3, 5, 2, 7), c(6, 2, 8, 1)),
            cbind(c(2, 0, 5), c(3, 6, 1)))
p_chk <- as.numeric(exact_rational(chk))
stopifnot(all(abs(p_chk / vapply(chk, function(y)
  fisher.test(y)$p.value, 0) - 1) < 1e-12))

ex_out <- exact_rational(lapply(sp[keep], `[[`, "y"))
p_exact <- as.numeric(ex_out)
# The strict definition, P(y) <= P(y_obs) with no tolerance, shows
# how much the 1 + 3.45e-7 threshold matters on these tables.
p_exact_tol0 <- as.numeric(exact_rational(lapply(sp[keep], `[[`, "y"),
                                          tol = 0))

res <- do.call(rbind, lapply(seq_along(keep), function(j) {
  y <- sp[[keep[j]]]$y
  storage.mode(y) <- "integer"
  data.frame(m = nrow(y), n = sum(y),
             workspace = ex_sp$workspace[keep[j]],
             p_exact = p_exact[j],
             p_exact_25 = ex_out[j],
             p_exact_tol0 = p_exact_tol0[j],
             p_fisher = oracle(y), p_sweep = sweep_k(y),
             p_tree = tree_k(y))
}))
res$err_fisher <- abs(res$p_fisher - res$p_exact)
res$err_sweep <- abs(res$p_sweep - res$p_exact)
res$err_tree <- abs(res$p_tree - res$p_exact)
write.csv(res, file.path(dd, "rx2_exact_rational.csv"),
          row.names = FALSE)
print(res[, c("m", "n", "workspace", "err_fisher", "err_sweep",
              "err_tree")], row.names = FALSE)

# Small-p gate: relative error against the exact rational value on
# tables with p far below the 1e-13 floor of a complement sum. The
# first four are from inst/tinytest/test_small_p.R.
sm <- list(
  cbind(c(20, 0, 0), c(0, 20, 20)),
  cbind(c(40, 0, 0, 0), c(0, 40, 40, 40)),
  cbind(c(25, 2, 1, 0, 0), c(1, 24, 25, 26, 25)),
  cbind(c(0, 6, 210), c(6, 0, 170)),
  cbind(c(60, 0, 0, 0), c(0, 60, 60, 60)),
  cbind(c(30, 30, 0, 0, 0, 0), c(0, 0, 30, 30, 30, 30)))
sm_out <- exact_rational(sm)
small <- do.call(rbind, lapply(seq_along(sm), function(j) {
  y <- sm[[j]]
  storage.mode(y) <- "integer"
  data.frame(m = nrow(y), n = sum(y),
             p_exact = as.numeric(sm_out[j]),
             p_exact_25 = sm_out[j],
             p_fisher = oracle(y), p_sweep = sweep_k(y),
             p_tree = tree_k(y))
}))
small$rel_fisher <- abs(small$p_fisher / small$p_exact - 1)
small$rel_sweep <- abs(small$p_sweep / small$p_exact - 1)
small$rel_tree <- abs(small$p_tree / small$p_exact - 1)
write.csv(small, file.path(dd, "rx2_small_p_rational.csv"),
          row.names = FALSE)
print(small[, c("m", "n", "p_exact", "rel_fisher", "rel_sweep",
                "rel_tree")], row.names = FALSE)

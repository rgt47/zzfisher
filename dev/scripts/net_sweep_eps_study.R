# net_sweep_eps_study.R
#
# Effect of the class-merge epsilon on the state-sweep kernel.
# eps = 1e-12 merges only floating-point ties (exactness-
# preserving); eps = 3.45254e-7 reproduces FEXACT's own grouping
# width. Measures, on the heavy cells of the benchmark grid, the
# speedup from the wider merge and the p-value error it introduces
# relative to fisher.test().
#
# Usage: Rscript analysis/scripts/net_sweep_eps_study.R

suppressMessages(pkgload::load_all(quiet = TRUE))
suppressMessages(library(microbenchmark))
set.seed(20260411)

TOL <- 3.45254e-7

rand_table <- function(m, rho) {
  R <- rep(rho, m)
  y <- vapply(R, function(ri) sample.int(ri + 1L, 1L) - 1L, integer(1))
  cbind(y, R - y)
}

cells <- expand.grid(m = c(6, 7, 8), rho = c(5, 8, 10))
rows <- list()
for (i in seq_len(nrow(cells))) {
  m <- cells$m[i]; rho <- cells$rho[i]
  for (j in 1:8) {
    dat <- rand_table(m, rho)
    if (any(colSums(dat) == 0)) next
    ref <- fisher.test(dat)$p.value
    p_tight <- .rx2_net_sweep_cpp(dat, 1e-12)
    p_wide <- .rx2_net_sweep_cpp(dat, TOL)
    t_tight <- median(microbenchmark(
      .rx2_net_sweep_cpp(dat, 1e-12), times = 15L)$time) / 1e3
    t_wide <- median(microbenchmark(
      .rx2_net_sweep_cpp(dat, TOL), times = 15L)$time) / 1e3
    rows[[length(rows) + 1L]] <- data.frame(
      m = m, rho = rho,
      err_tight = abs(p_tight - ref) / ref,
      err_wide = abs(p_wide - ref) / ref,
      t_tight_us = t_tight, t_wide_us = t_wide,
      speedup = t_tight / t_wide)
  }
}
d <- do.call(rbind, rows)
agg <- aggregate(cbind(err_tight, err_wide, t_tight_us, t_wide_us,
                       speedup) ~ m + rho, d, median)
agg[, 3:4] <- signif(agg[, 3:4], 2)
agg[, 5:7] <- round(agg[, 5:7], 1)
print(agg, row.names = FALSE)
cat(sprintf("\nmax relative error, tight eps: %.2e\n", max(d$err_tight)))
cat(sprintf("max relative error, FEXACT eps: %.2e\n", max(d$err_wide)))
cat(sprintf("median speedup from FEXACT eps: %.1f\n", median(d$speedup)))

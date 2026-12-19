# check_fexact_wide_overflow.R
#
# Tests a reported defect: that R's FEXACT (stats::fisher.test) can
# overflow 32-bit integers on wide 2 x c tables (c >= 21) and return a
# wrong p-value without an error. The report is the README of an
# unrefereed port, not a published result.
#
# Reference values come from two compendium kernels that share no
# code with FEXACT or with each other: the m x c network routine
# (.rxc_net_sweep_cpp) and the second-generation tree routine
# (.rxc_tree_dp_cpp). The two-column kernels (.rx2_*) are limited to
# 20 rows and cannot take c >= 21. Result of the first run
# (2026-11-23): no silent error; on 3 of 72 tables fisher.test stopped
# with 'integer overflow in exact computation'. Each computation runs in a forked
# child with a time budget, so one slow table cannot stall the run.
# A FEXACT deviation counts only where the two references agree.
#
#   FISHER_O2_LIB=<lib> Rscript analysis/scripts/check_fexact_wide_overflow.R
#
# Output: analysis/data/derived_data/fexact_wide_overflow.csv

o2_lib <- Sys.getenv('FISHER_O2_LIB')
if (nzchar(o2_lib)) {
  library(fisherexacttestrx2, lib.loc = o2_lib)
} else {
  pkgload::load_all('.', quiet = TRUE)
}
library(parallel)
ns <- asNamespace('fisherexacttestrx2')
net <- get('.rxc_net_sweep_cpp', ns)
tree <- get('.rxc_tree_dp_cpp', ns)
budget <- as.numeric(Sys.getenv('RXC_BUDGET', '60'))

with_budget <- function(f) {
  job <- mcparallel(f())
  res <- mccollect(job, wait = FALSE, timeout = budget)
  if (is.null(res)) {
    tools::pskill(job$pid, tools::SIGKILL)
    suppressWarnings(try(mccollect(job), silent = TRUE))
    return(NA_real_)
  }
  v <- res[[1]]
  if (inherits(v, 'try-error') || !is.numeric(v)) NA_real_ else v
}
fisher_p <- function(x) {
  tryCatch(fisher.test(x, workspace = 2e8)$p.value,
           error = function(e) NA_real_)
}
rel <- function(a, b) abs(a - b) / b

draw <- function(cc, lam) {
  repeat {
    d <- matrix(rpois(2 * cc, lam), nrow = 2)
    if (all(colSums(d) > 0) && all(rowSums(d) > 0)) {
      storage.mode(d) <- 'integer'
      return(d)
    }
  }
}

set.seed(20261123)
grid <- expand.grid(rep = 1:4, lam = c(0.5, 1, 1.5),
                    cc = c(18, 20, 21, 22, 24, 26))
out <- 'analysis/data/derived_data/fexact_wide_overflow.csv'
rows <- list()
for (k in seq_len(nrow(grid))) {
  d <- draw(grid$cc[k], grid$lam[k])
  p_net <- with_budget(function() net(d))
  p_tree <- with_budget(function() tree(d))
  p_f <- with_budget(function() fisher_p(d))
  p_ft <- with_budget(function() fisher_p(t(d)))
  # An NA from fisher.test is either an error or the time budget;
  # errors return at once, so record the message outside the fork.
  f_err <- if (is.na(p_f)) {
    tryCatch({
      fisher.test(d, workspace = 2e8)
      'timeout'
    }, error = function(e) conditionMessage(e))
  } else ''
  r <- data.frame(cc = grid$cc[k], lam = grid$lam[k], n = sum(d),
                  fisher_error = f_err,
                  colsum_max = max(colSums(d)),
                  table = paste(d, collapse = ','),
                  p_net = p_net, p_tree = p_tree, p_fisher = p_f,
                  p_fisher_t = p_ft, ref_agree = rel(p_tree, p_net),
                  dev_fisher = rel(p_f, p_net),
                  dev_fisher_t = rel(p_ft, p_net))
  rows[[k]] <- r
  cat(sprintf('2 x %d lam %.1f n %3d  net %.6g  tree %.6g  fisher %.6g  dev %.1e\n',
              r$cc, r$lam, r$n, p_net, p_tree, p_f, r$dev_fisher))
  write.csv(do.call(rbind, rows), out, row.names = FALSE)
}
res <- do.call(rbind, rows)
ok <- !is.na(res$ref_agree) & res$ref_agree < 1e-9
cat('\ntables:', nrow(res), ' references agree on:', sum(ok), '\n')
agg <- aggregate(dev_fisher ~ cc, res[ok, ], max, na.action = na.pass)
print(agg, digits = 3)
bad <- res[ok & !is.na(res$dev_fisher) & res$dev_fisher > 1e-6, ]
cat('tables with fisher.test off by more than 1e-6:', nrow(bad), '\n')

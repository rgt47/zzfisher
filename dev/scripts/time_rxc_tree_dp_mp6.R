# time_rxc_tree_dp_mp6.R
#
# One solve of problem 6 of Mehta and Patel (1983) by the
# second-generation tree kernel (.rxc_tree_dp_cpp), under a longer
# budget than the 120 s of benchmark_rxc_tree_dp_fexact.R, which it
# exceeds. Records whether the solve finished and its wall time.
#
#   FISHER_O2_LIB=<lib> Rscript analysis/scripts/time_rxc_tree_dp_mp6.R
#
# Output: analysis/data/derived_data/rxc_tree_dp_mp6.csv

o2_lib <- Sys.getenv('FISHER_O2_LIB')
if (!nzchar(o2_lib)) {
  stop('Set FISHER_O2_LIB to an R CMD INSTALL library; ',
       'load_all() builds are not valid for timing.')
}
library(fisherexacttestrx2, lib.loc = o2_lib)
library(parallel)
k_dp <- get('.rxc_tree_dp_cpp', asNamespace('fisherexacttestrx2'))
budget_s <- as.numeric(Sys.getenv('RXC_MP6_BUDGET', '600'))

mp6 <- matrix(c(1,2,2,1,1,0,1, 2,0,0,2,3,0,0, 0,1,1,1,2,7,3,
                1,1,2,0,0,0,1, 0,1,1,1,1,0,0), nrow = 5, byrow = TRUE)
storage.mode(mp6) <- 'integer'

job <- mcparallel({
  t0 <- proc.time()[['elapsed']]
  p <- k_dp(mp6)
  list(p = p, secs = proc.time()[['elapsed']] - t0)
})
res <- mccollect(job, wait = FALSE, timeout = budget_s)
if (is.null(res)) {
  tools::pskill(job$pid, tools::SIGKILL)
  out <- data.frame(budget_s = budget_s, finished = FALSE,
                    secs = NA_real_, p_dp = NA_real_, p_fexact = NA_real_)
} else {
  v <- res[[1]]
  pf <- fisher.test(mp6, workspace = 2e8)$p.value
  out <- data.frame(budget_s = budget_s, finished = TRUE, secs = v$secs,
                    p_dp = v$p, p_fexact = pf)
}
out$date <- format(Sys.time(), '%Y-%m-%d %H:%M %Z')
write.csv(out, 'analysis/data/derived_data/rxc_tree_dp_mp6.csv',
          row.names = FALSE)
print(out)

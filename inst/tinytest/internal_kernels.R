# internal_kernels.R
#
# The internal kernels covered by reference_internal_pvalues.rds, by
# the label used in that file. Read by test_reference_internal.R and
# by tools/make-reference-internal.R; not itself a test file.

internal_kernels <- list(
  net_tree    = list('.rxc_net_tree_cpp'),
  net_tree_r  = list('.rxc_net_tree'),
  net_only    = list('.rxc_net_only_cpp'),
  net_plain   = list('.rxc_net_plain_cpp'),
  net_graph   = list('.rxc_net_graph_cpp'),
  net_keys    = list('.rxc_net_keys_cpp'),
  net_lazy    = list('.rxc_net_lazy_cpp'),
  net_exact   = list('.rxc_net_exact_cpp'),
  tree_walk   = list('.rxc_tree_walk_cpp'),
  tree_twocol = list('.rxc_tree_twocol_cpp'),
  tree_twocol_r = list('.rxc_tree_twocol'),
  net_g2      = list('.rxc_net_g2_cpp'),
  net_g2_fisher = list('.rxc_net_g2_cpp', stat = 'fisher'),
  net_sweep   = list('.rx2_net_sweep_cpp', two_col = TRUE),
  net_sweep_log = list('.rx2_net_sweep_log_cpp', two_col = TRUE),
  tree_peak   = list('.rx2_tree_peak_c', two_col = TRUE),
  tree_scan   = list('.rx2_tree_scan_cpp', two_col = TRUE)
)

# The p-value of one kernel, or NA for a two-column kernel on a table
# that does not have two columns.
internal_p <- function(label, x, ns) {
  k <- internal_kernels[[label]]
  if (isTRUE(k$two_col) && ncol(x) != 2L) return(NA_real_)
  k$two_col <- NULL
  as.numeric(do.call(get(k[[1]], envir = ns), c(list(x), k[-1])))
}

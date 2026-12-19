# make-reference-pvalues.R
#
# Writes inst/tinytest/reference_pvalues.rds: a fixed grid of tables
# (the grid of the former tools/sync-equivalence.R, seed 42) and the
# p-value every entry point returns for each. test_reference.R checks
# that later builds still return these values. It replaced the
# cross-build comparison of the sync from the research workspace when
# the code was consolidated here (2026-12-18).
#
# Rerun only on purpose, when a change is meant to alter p-values,
# and say so in NEWS.md.
#
# Usage (from the package root): Rscript tools/make-reference-pvalues.R

pkgload::load_all('.', quiet = TRUE)

algos <- c('tree_memo', 'tree_dp', 'tree_memo_c', 'tree_s4_c',
           'tree_memo_cpp', 'tree_dp_cpp', 'net_vander_cpp',
           'net_dp_cpp', 'net_sweep_cpp', 'net_tree_cpp')

set.seed(42)
cases <- list()
for (m in 2:7) {
  for (rep in 1:6) {
    lambda <- if (rep <= 3) 4 else 12
    cases[[length(cases) + 1L]] <- list(shape = 'rx2',
      dat = matrix(rpois(m * 2, lambda), nrow = m))
  }
}
for (dims in list(c(2, 3), c(3, 3), c(3, 4), c(4, 3))) {
  for (rep in 1:3) {
    cases[[length(cases) + 1L]] <- list(shape = 'rxc',
      dat = matrix(rpois(dims[1] * dims[2], 3), nrow = dims[1],
        ncol = dims[2]))
  }
}
for (dims in list(c(2, 2, 2), c(2, 2, 3), c(2, 3, 2))) {
  for (rep in 1:3) {
    cases[[length(cases) + 1L]] <- list(shape = 'rxck',
      dat = array(rpois(prod(dims), 4), dim = dims))
  }
}
keep <- vapply(cases, function(cs) {
  d <- cs$dat
  if (length(dim(d)) == 3) {
    all(apply(d, 3, sum) > 0) && all(margin.table(d, 1) > 0) &&
      all(margin.table(d, 2) > 0)
  } else {
    all(rowSums(d) > 0) && all(colSums(d) > 0)
  }
}, logical(1))
cases <- cases[keep]

ref <- list()
for (i in seq_along(cases)) {
  cs <- cases[[i]]
  fns <- if (cs$shape == 'rxck') c(algos, 'net_ci_cpp') else algos
  for (a in fns) {
    ref[[paste(i, a, sep = '|')]] <- tryCatch(get(a)(cs$dat)$p.value,
      error = function(e) paste('ERR:', conditionMessage(e)))
  }
}
saveRDS(list(cases = cases, ref = ref,
  made = format(Sys.Date()), r = R.version.string),
  file.path('inst', 'tinytest', 'reference_pvalues.rds'))
cat(length(cases), 'cases,', length(ref), 'values,',
  sum(vapply(ref, is.character, logical(1))), 'errors\n')

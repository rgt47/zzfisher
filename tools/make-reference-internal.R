# make-reference-internal.R
#
# Writes inst/tinytest/reference_internal_pvalues.rds: a fixed set of
# tables and the p-value each internal kernel returns for each.
# test_reference_internal.R checks that later builds still return
# these values. The exported entry points have their own file
# (make-reference-pvalues.R); this one covers the kernels they do not
# reach: the earlier network versions, the network without tree
# steps, the second tree kernel and the pure R versions.
#
# Rerun only on purpose, when a change is meant to alter p-values,
# and say so in NEWS.md.
#
# Usage (from the package root): Rscript tools/make-reference-internal.R

pkgload::load_all('.', quiet = TRUE)
ns <- asNamespace('zzfisher')

source(file.path('inst', 'tinytest', 'internal_kernels.R'))

set.seed(20261223)
cases <- list()
add <- function(x) {
  storage.mode(x) <- 'integer'
  cases[[length(cases) + 1L]] <<- x
}
draw <- function(m, c, lambda) {
  repeat {
    x <- matrix(rpois(m * c, lambda), m, c)
    if (all(rowSums(x) > 0) && all(colSums(x) > 0)) return(x)
  }
}
for (d in list(c(3, 2), c(5, 2), c(8, 2), c(2, 3), c(2, 5), c(2, 8),
               c(3, 3), c(3, 4), c(4, 3), c(4, 4), c(5, 3), c(3, 5))) {
  for (lambda in c(1, 2, 3)) add(draw(d[1], d[2], lambda))
}
# Tied margins, an empty row, an empty column, and a small p-value.
add(matrix(c(3, 0, 1, 0, 3, 1, 1, 1, 2), 3))
add(matrix(c(2, 0, 0, 0, 2, 0, 0, 0, 2), 3))
add(rbind(c(3, 1, 2), 0, c(1, 4, 2)))
add(cbind(c(3, 1, 2), 0, c(1, 4, 2)))
add(diag(c(9, 9, 9)))
add(cbind(c(20, 1, 0), c(0, 2, 18)))

ref <- list()
for (i in seq_along(cases)) {
  for (k in names(internal_kernels)) {
    ref[[paste(i, k, sep = '|')]] <- tryCatch(
      internal_p(k, cases[[i]], ns), error = function(e) 'ERR')
  }
}
saveRDS(list(cases = cases, ref = ref, made = format(Sys.Date()),
  r = R.version.string),
  file.path('inst', 'tinytest', 'reference_internal_pvalues.rds'))
cat(length(cases), 'cases,', length(ref), 'values,',
  sum(vapply(ref, is.character, logical(1))), 'errors\n')

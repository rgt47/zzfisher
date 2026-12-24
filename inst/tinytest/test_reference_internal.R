library(tinytest)

# Every internal kernel must still return the p-values stored in
# reference_internal_pvalues.rds (tools/make-reference-internal.R),
# and must still fail where it failed then. This guards kernels that
# test_reference.R, which goes through the exported functions, does
# not reach. The tolerance is wider than there because the network
# kernels merge partial tables whose weights agree to about 1e-10.

source('internal_kernels.R', local = TRUE)
ns <- environment(net_tree_cpp)
ri <- readRDS('reference_internal_pvalues.rds')
expect_identical(
  sort(unique(sub('^[0-9]+[|]', '', names(ri$ref)))),
  sort(names(internal_kernels)),
  info = 'the stored values cover every listed kernel')
for (key in names(ri$ref)) {
  parts <- strsplit(key, '|', fixed = TRUE)[[1]]
  want <- ri$ref[[key]]
  got <- tryCatch(
    internal_p(parts[2], ri$cases[[as.integer(parts[1])]], ns),
    error = function(e) 'ERR')
  if (is.character(want)) {
    expect_identical(got, want, info = paste(key, 'still errors'))
  } else if (is.na(want)) {
    expect_true(is.na(got), info = paste(key, 'does not apply'))
  } else {
    expect_true(is.numeric(got) &&
      abs(got - want) <= 1e-10 * max(abs(want), 1e-300),
      info = paste(key, 'returns the stored p-value'))
  }
}

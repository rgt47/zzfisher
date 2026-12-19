library(tinytest)

# Every entry point must still return the p-values stored in
# reference_pvalues.rds (tools/make-reference-pvalues.R) for a fixed
# grid of r x 2, r x c and r x c x k tables, and must still fail where
# it failed then. This guards against a change that alters a result
# by accident.

rp <- readRDS('reference_pvalues.rds')
for (key in names(rp$ref)) {
  parts <- strsplit(key, '|', fixed = TRUE)[[1]]
  dat <- rp$cases[[as.integer(parts[1])]]$dat
  want <- rp$ref[[key]]
  got <- tryCatch(get(parts[2])(dat)$p.value,
    error = function(e) paste('ERR:', conditionMessage(e)))
  if (is.character(want)) {
    expect_identical(got, want, info = paste(key, 'still errors'))
  } else {
    expect_true(is.numeric(got) &&
      abs(got - want) <= 1e-12 * max(abs(want), 1e-300),
      info = paste(key, 'returns the stored p-value'))
  }
}

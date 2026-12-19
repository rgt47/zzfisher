## After folding v5x_cand3.cpp into src/rxc_net_bound2.cpp: the
## package build must return the same p-values as the snapshot on the
## check, grid, small-p and wide tables, refuse a 70 x 70 table, and
## run at the snapshot's speed (paired with it and with the unchanged
## version 5 copy, v5x_base.cpp, on the grid tables with a side of 3).
##
## usage: FISHER_O2_LIB=<lib> Rscript v5x_fold_check.R
## Output: analysis/data/derived_data/rxc_net_bound_profile/
##   v5x_fold_check.csv
here <- dirname(normalizePath(sub('--file=', '',
  grep('--file=', commandArgs(FALSE), value = TRUE))))
out <- file.path(here, '..', '..', 'data', 'derived_data',
  'rxc_net_bound_profile')
o2 <- Sys.getenv('FISHER_O2_LIB')
stopifnot(nzchar(o2))
suppressMessages(library(microbenchmark))
pkg <- get('.rxc_net_bound2_cpp',
  asNamespace(loadNamespace('fisherexacttestrx2', lib.loc = o2)))
Sys.setenv(PKG_CXXFLAGS = '-O2')
for (f in c('v5x_base.cpp', 'v5x_cand3.cpp')) Rcpp::sourceCpp(
  file.path(here, f), cacheDir = file.path(tempdir(), 'build'))
source(file.path(here, 'v5x_tables.R'))
all <- c(check, grid, smallp, wide)
d <- sapply(all, function(x) {
  x <- as_int(x); a <- v5x_cand3(x); abs(pkg(x) - a) / a
})
cat(sprintf('%d tables: max relative difference package vs snapshot %.1e\n',
  length(d), max(d)))
ref <- sapply(check, function(x) fisher.test(as_int(x),
  workspace = 2e8)$p.value)
dev <- max(abs(sapply(check, function(x) pkg(as_int(x))) - ref))
cat(sprintf('max |p - fisher.test| on the 90 check tables %.1e\n', dev))
stopifnot(max(d) == 0, dev < 1e-10, inherits(tryCatch(pkg(diag(1L, 70)),
  error = function(e) e), 'error'))
s3 <- grid[sapply(grid, function(x) min(dim(x))) == 3]
C_Fexact <- stats:::C_Fexact
fx <- function(x) .Call(C_Fexact, x, c(-1, 100, 0), 2e5, 30L)
res <- do.call(rbind, lapply(names(s3), function(nm) {
  x <- as_int(s3[[nm]])
  mb <- suppressWarnings(microbenchmark(fexact = fx(x), base = v5x_base(x),
    snap = v5x_cand3(x), pkg = pkg(x), times = 201L,
    control = list(order = 'random')))
  data.frame(table = nm, t(tapply(mb$time, mb$expr, median) / 1e3))
}))
write.csv(res, file.path(out, 'v5x_fold_check.csv'), row.names = FALSE)
cat(sprintf(paste0('%d tables with a side of 3: package / snapshot median ',
  '%.3f; package / version 5 copy %.3f; package / FEXACT %.3f, faster ',
  'on %d\n'), nrow(res), median(res$pkg / res$snap),
  median(res$pkg / res$base), median(res$pkg / res$fexact),
  sum(res$pkg < res$fexact)))

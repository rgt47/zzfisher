## The package build of src/rxc_net_bound_lean.cpp
## (.rxc_net_bound_lean_cpp) against its timed snapshot v5x_lean.cpp:
## identical p-values on the check, grid, small-p and wide tables,
## agreement with fisher.test() on the 90 check tables, and the
## snapshot's speed (paired, with version 4 and raw FEXACT, on the 51
## profiling tables).
##
## usage: FISHER_O2_LIB=<lib> Rscript v5x_lean_check.R
## Output: analysis/data/derived_data/rxc_net_bound_profile/
##   v5x_lean_check.csv
here <- dirname(normalizePath(sub('--file=', '',
  grep('--file=', commandArgs(FALSE), value = TRUE))))
out <- file.path(here, '..', '..', 'data', 'derived_data',
  'rxc_net_bound_profile')
o2 <- Sys.getenv('FISHER_O2_LIB')
stopifnot(nzchar(o2))
suppressMessages(library(microbenchmark))
ns <- asNamespace(loadNamespace('fisherexacttestrx2', lib.loc = o2))
pkg <- get('.rxc_net_bound_lean_cpp', ns)
v4 <- get('.rxc_net_bound_cpp', ns)
Sys.setenv(PKG_CXXFLAGS = '-O2')
Rcpp::sourceCpp(file.path(here, 'v5x_lean.cpp'),
  cacheDir = file.path(tempdir(), 'build'))
source(file.path(here, 'v5x_tables.R'))
all <- c(check, grid, smallp, wide)
d <- sapply(all, function(x) {
  x <- as_int(x); a <- v5x_lean(x); abs(pkg(x) - a) / a
})
ref <- sapply(check, function(x) fisher.test(as_int(x),
  workspace = 2e8)$p.value)
dev <- max(abs(sapply(check, function(x) pkg(as_int(x))) - ref))
cat(sprintf(paste0('%d tables: max relative difference package vs ',
  'snapshot %.1e; max |p - fisher.test| on the check tables %.1e\n'),
  length(d), max(d), dev))
stopifnot(max(d) == 0, dev < 1e-10)
C_Fexact <- stats:::C_Fexact
fx <- function(x) .Call(C_Fexact, x, c(-1, 100, 0), 2e5, 30L)
res <- do.call(rbind, lapply(names(prof), function(nm) {
  x <- as_int(prof[[nm]])
  nt <- if (system.time(v4(x))[['elapsed']] > 0.002) 21L else 201L
  mb <- suppressWarnings(microbenchmark(fexact = fx(x), v4 = v4(x),
    snap = v5x_lean(x), pkg = pkg(x), times = nt,
    control = list(order = 'random')))
  data.frame(table = nm, t(tapply(mb$time, mb$expr, median) / 1e3))
}))
write.csv(res, file.path(out, 'v5x_lean_check.csv'), row.names = FALSE)
cat(sprintf(paste0('%d profiling tables: package / snapshot median %.3f; ',
  'package / version 4 %.3f; package / FEXACT %.3f\n'), nrow(res),
  median(res$pkg / res$snap), median(res$pkg / res$v4),
  median(res$pkg / res$fexact)))

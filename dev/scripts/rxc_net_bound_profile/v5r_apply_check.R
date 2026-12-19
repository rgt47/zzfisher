## After applying the C++ review to both kernels: the package build of
## version 5 must equal the snapshot v5r_all3.cpp exactly, and the
## package build of the lean kernel must equal v5r_lean.cpp exactly and
## agree with its predecessor v5x_lean.cpp (p-values to rounding of
## the log-factorial table, per-layer counters exactly). Both must
## agree with fisher.test() on the 90 check tables and refuse NA,
## negative entries, an over-large total and (version 5) a 70 x 70
## table. Paired timing of the new lean kernel against the old one,
## version 4 and raw FEXACT on the grid, profiling and wide tables.
##
## usage: FISHER_O2_LIB=<lib> Rscript v5r_apply_check.R
## Output: analysis/data/derived_data/rxc_net_bound_profile/
##   v5r_apply_check.csv
here <- dirname(normalizePath(sub('--file=', '',
  grep('--file=', commandArgs(FALSE), value = TRUE))))
out <- file.path(here, '..', '..', 'data', 'derived_data',
  'rxc_net_bound_profile')
o2 <- Sys.getenv('FISHER_O2_LIB')
stopifnot(nzchar(o2))
suppressMessages(library(microbenchmark))
ns <- asNamespace(loadNamespace('fisherexacttestrx2', lib.loc = o2))
pk5 <- get('.rxc_net_bound2_cpp', ns)
pkl <- get('.rxc_net_bound_lean_cpp', ns)
v4 <- get('.rxc_net_bound_cpp', ns)
Sys.setenv(PKG_CXXFLAGS = '-O2')
for (f in c('v5r_all3.cpp', 'v5r_lean.cpp', 'v5x_lean.cpp')) Rcpp::sourceCpp(
  file.path(here, f), cacheDir = file.path(tempdir(), 'build'))
source(file.path(here, 'v5x_tables.R'))
all <- c(check, grid, smallp, wide)
d <- t(sapply(all, function(x) {
  x <- as_int(x)
  a <- pkl(x, stats = TRUE); b <- v5x_lean(x, stats = TRUE)
  c(v5 = abs(pk5(x) - v5r_all3(x)), lean = abs(a$p - v5r_lean(x)),
    lean_old = abs(a$p - b$p) / b$p,
    same = is.null(a$layers) || isTRUE(all.equal(as.matrix(a$layers),
      as.matrix(b$layers), tolerance = 0, check.attributes = FALSE)))
}))
ref <- sapply(check, function(x) fisher.test(as_int(x),
  workspace = 2e8)$p.value)
f5 <- max(abs(sapply(check, function(x) pk5(as_int(x))) - ref))
fl <- max(abs(sapply(check, function(x) pkl(as_int(x))) - ref))
cat(sprintf(paste0('%d tables: package v5 - snapshot max %.1e; package ',
  'lean - snapshot max %.1e; new lean vs old lean max rel %.1e, counters ',
  'equal on %d\n'), nrow(d), max(d[, 'v5']), max(d[, 'lean']),
  max(d[, 'lean_old']), sum(d[, 'same'])))
cat(sprintf('max |p - fisher.test| on 90 tables: v5 %.1e, lean %.1e\n',
  f5, fl))
bad <- list(na = matrix(c(1L, NA, 2L, 3L), 2),
  neg = matrix(c(1L, -1L, 2L, 3L), 2),
  bigtot = matrix(c(2000000000L, 2000000000L, 1L, 1L, 1L, 1L), 2))
refused <- function(k, x) inherits(tryCatch(k(x), error = function(e) e),
  'error')
stopifnot(max(d[, 'v5']) == 0, max(d[, 'lean']) == 0,
  max(d[, 'lean_old']) < 1e-12, all(d[, 'same'] == 1), f5 < 1e-12,
  fl < 1e-12, all(sapply(bad, function(x) refused(pk5, x) &&
    refused(pkl, x))), refused(pk5, diag(1L, 70)))
cat('refused inputs: NA, negative, over-large total (both); 70 x 70 (v5)\n')
C_Fexact <- stats:::C_Fexact
fx <- function(x) .Call(C_Fexact, x, c(-1, 100, 0), 2e5, 30L)
tabs <- c(prof, grid, wide)
res <- do.call(rbind, lapply(names(tabs), function(nm) {
  x <- as_int(tabs[[nm]])
  nt <- if (system.time(v4(x))[['elapsed']] > 0.002) 21L else 201L
  mb <- suppressWarnings(microbenchmark(fexact = fx(x), v4 = v4(x),
    lean_old = v5x_lean(x), lean = pkl(x), v5 = pk5(x), times = nt,
    control = list(order = 'random')))
  data.frame(table = nm, short = min(dim(x)),
    t(tapply(mb$time, mb$expr, median) / 1e3))
}))
write.csv(res, file.path(out, 'v5r_apply_check.csv'), row.names = FALSE)
g <- res[grepl('^g', res$table), ]
q <- res$lean / res$lean_old
cat(sprintf(paste0('%d tables: new lean / old lean median %.3f, range ',
  '%.3f to %.3f\n'), nrow(res), median(q), min(q), max(q)))
cat(sprintf(paste0('grid (%d): lean / v4 median %.2f; lean / FEXACT %.2f, ',
  'faster on %d; v5 / FEXACT %.2f, faster on %d\n'), nrow(g),
  median(g$lean / g$v4), median(g$lean / g$fexact), sum(g$lean < g$fexact),
  median(g$v5 / g$fexact), sum(g$v5 < g$fexact)))

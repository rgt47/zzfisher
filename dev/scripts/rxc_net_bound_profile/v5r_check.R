## C++ review copy of v5x_check.R: the unchanged kernel is v5r_base.cpp (the
## current src/rxc_net_bound2.cpp) and outputs carry the prefix v5r_.
## Correctness of v5x variants: p-values against fisher.test() on the
## 90 tables of v5_check.R and against the unchanged kernel
## (v5r_base.cpp) on those, the 200 grid tables and three small-p
## tables (relative difference); with FISHER_O2_LIB set, also against
## the network sweep kernel on the heavy tied tables on which FEXACT
## overflows, and on twelve wide two- and three-row tables. A 70 x 70
## table must be refused with an error. Per-layer counters are compared with the base and the
## number of tables that differ is reported (variants that change
## what is carried or built are expected to differ).
##
## usage: [FISHER_O2_LIB=<lib>] Rscript v5r_check.R <tag>
##          <name=file.cpp:export> ...
## Output: analysis/data/derived_data/rxc_net_bound_profile/
##   v5r_check_<tag>.csv
args <- commandArgs(TRUE)
here <- dirname(normalizePath(sub('--file=', '',
  grep('--file=', commandArgs(FALSE), value = TRUE))))
out <- file.path(here, '..', '..', 'data', 'derived_data',
  'rxc_net_bound_profile')
Sys.setenv(PKG_CXXFLAGS = '-O2')
cache <- file.path(tempdir(), 'build')
Rcpp::sourceCpp(file.path(here, 'v5r_base.cpp'), cacheDir = cache)
kern <- list()
for (v in strsplit(args[-1], '[=:]')) {
  Rcpp::sourceCpp(file.path(here, v[2]), cacheDir = cache)
  kern[[v[1]]] <- get(v[3])
}
source(file.path(here, 'v5x_tables.R'))
ref_check <- sapply(check, function(x)
  fisher.test(as_int(x), workspace = 2e8)$p.value)
sets <- list(check = check, grid = grid, smallp = smallp, wide = wide)
o2 <- Sys.getenv('FISHER_O2_LIB')
if (nzchar(o2)) {
  sweep <- get('.rxc_net_sweep_cpp',
    asNamespace(loadNamespace('fisherexacttestrx2', lib.loc = o2)))
  set.seed(20261125L)
  hv <- list()
  for (s in list(c(7, 6, 6), c(8, 5, 6), c(6, 7, 7), c(6, 6, 9)))
    for (r in 1:2) repeat {
      x <- rand_tied(s[1], s[2], s[3])
      if (all(colSums(x) > 0) && all(rowSums(x) > 0)) {
        hv[[sprintf('hv_%dx%d_%d', s[1], s[2], r)]] <- x; break
      }
    }
  sets$heavy_tied <- hv
}
res <- list()
for (sn in names(sets)) for (nm in names(sets[[sn]])) {
  x <- as_int(sets[[sn]][[nm]])
  b <- v5r_base(x, stats = TRUE)
  row <- data.frame(set = sn, table = nm, p_base = b$p,
    dev_base_fisher = if (sn == 'check') abs(b$p - ref_check[[nm]]) else NA,
    dev_base_sweep = if (sn == 'heavy_tied') abs(b$p - sweep(x)) else NA)
  for (k in names(kern)) {
    s <- kern[[k]](x, stats = TRUE)
    row[[paste0('rel_', k)]] <- abs(s$p - b$p) / b$p
    row[[paste0('fisher_', k)]] <- if (sn == 'check')
      abs(s$p - ref_check[[nm]]) else NA
    row[[paste0('sweep_', k)]] <- if (sn == 'heavy_tied')
      abs(s$p - sweep(x)) else NA
    row[[paste0('same_', k)]] <- is.null(b$layers) ||
      (identical(dim(s$layers), dim(b$layers)) &&
       isTRUE(all.equal(as.matrix(s$layers), as.matrix(b$layers),
         tolerance = 0, check.attributes = FALSE)))
  }
  res[[length(res) + 1L]] <- row
}
## a table with more rows than the state key allows must be refused
## with an error, not read past the fixed arrays
big <- diag(1L, 70)
for (k in names(kern)) stopifnot(inherits(tryCatch(kern[[k]](big),
  error = function(e) e), 'error'))
res <- do.call(rbind, res)
write.csv(res, file.path(out, sprintf('v5r_check_%s.csv', args[1])),
  row.names = FALSE)
cat(sprintf('%d tables (%s)\n', nrow(res), paste(names(table(res$set)),
  table(res$set), collapse = ', ')))
for (k in names(kern)) {
  mx <- function(col) max(res[[paste0(col, k)]], na.rm = TRUE)
  cat(sprintf(paste0('%-8s max rel diff from base %.2e (small p %.2e); ',
    'max |p - fisher.test| %.2e; heavy tied vs sweep %s; counters ',
    'equal on %d of %d\n'), k, mx('rel_'),
    max(res[[paste0('rel_', k)]][res$set == 'smallp']), mx('fisher_'),
    if (nzchar(o2)) sprintf('%.2e', mx('sweep_')) else 'not run',
    sum(res[[paste0('same_', k)]]), nrow(res)))
  stopifnot(mx('rel_') < 1e-9, mx('fisher_') < 1e-10,
    max(res[[paste0('rel_', k)]][res$set == 'smallp']) < 1e-12)
}

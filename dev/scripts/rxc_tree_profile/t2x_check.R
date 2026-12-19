## Correctness of t2x variants: p-values against fisher.test, the
## unchanged kernel (t2x_base.cpp), the frozen first-generation kernel
## and version 5, on the check set, the small and mid tables of the
## timing sets, and the small-p tables.
##
## usage: FISHER_O2_LIB=<lib> Rscript t2x_check.R <tag> <name=file:export> ...
## Output: derived_data/rxc_tree_profile/t2x_check_<tag>.csv
args <- commandArgs(TRUE)
source(file.path(dirname(normalizePath(sub('--file=', '', grep('--file=',
  commandArgs(FALSE), value = TRUE)))), 't2x_common.R'))
kern <- parse_vars(args[-1])
o2 <- Sys.getenv('FISHER_O2_LIB'); stopifnot(nzchar(o2))
memo <- get('.rxc_tree_memo_cpp',
  asNamespace(loadNamespace('fisherexacttestrx2', lib.loc = o2)))
pkg <- get('.rxc_tree_dp_cpp', asNamespace('fisherexacttestrx2'))
sets <- list(check = check, grid = keep(grid, c('small', 'mid')),
  sparse = sparse, fixed = fixed[c('mp1', 'mp2', 'r4x4n40', 'r3x5n50',
    'r5x3n50', 'r4x5n36', 'r5x4n36', 'r3x4n90', 'r3x3n150')],
  smallp = smallp)
res <- list()
for (sn in names(sets)) for (nm in names(sets[[sn]])) {
  x <- as_int(sets[[sn]][[nm]])
  p_f <- fisher.test(x, workspace = 2e7)$p.value
  p_b <- k_base(x)
  d <- data.frame(set = sn, table = nm, m = nrow(x), c = ncol(x),
    n = sum(x), p = p_b, base_fisher = abs(p_b - p_f),
    base_pkg = abs(p_b - pkg(x)),
    base_memo = if (sn %in% c('check', 'sparse', 'smallp'))
      abs(p_b - memo(x)) else NA,
    base_v5 = abs(p_b - k_v5(x)))
  for (k in names(kern)) {
    p_k <- kern[[k]](x)
    d[[paste0('abs_', k)]] <- abs(p_k - p_f)
    d[[paste0('rel_', k)]] <- abs(p_k - p_b) / p_b
  }
  res[[length(res) + 1L]] <- d
}
res <- do.call(rbind, res)
write.csv(res, file.path(out, sprintf('t2x_check_%s.csv', args[1])),
  row.names = FALSE)
cat(sprintf('%d tables; base: max |p - fisher| %.2e, |p - pkg| %.2e, |p - memo| %.2e, |p - v5| %.2e\n',
  nrow(res), max(res$base_fisher), max(res$base_pkg),
  max(res$base_memo, na.rm = TRUE), max(res$base_v5)))
ok <- TRUE
for (k in names(kern)) {
  a <- max(res[[paste0('abs_', k)]]); r <- max(res[[paste0('rel_', k)]])
  rs <- max(res[[paste0('rel_', k)]][res$set == 'smallp'])
  cat(sprintf('%s: max |p - fisher| %.2e; max rel to base %.2e; small-p rel %.2e\n',
    k, a, r, rs))
  ok <- ok && a < 1e-10 && rs < 1e-12
}
if (!ok) quit(status = 1)

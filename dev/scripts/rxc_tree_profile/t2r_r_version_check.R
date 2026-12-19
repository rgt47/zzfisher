## The pure R version of the tree kernel (R/rxc_tree_dp.R, sourced from
## the working tree) against the C++ kernel of the installed package:
## p-values, and the work counters (nodes, children tested, children
## entered, last-column problems) against the counting copy
## t2x_cand_count.cpp, on the check, small-p, sparse and fixed tables
## and the small and mid tables of the grid; p-values against
## fisher.test() on the check tables. Tables on which the R version
## would take long (C++ over 1 ms) are skipped. Also checks that the
## installed kernel returns the same bits as the snapshot it was taken
## from (t2r_all.cpp), and the refused inputs.
##
## usage: FISHER_O2_LIB=<lib> Rscript t2r_r_version_check.R
## Output: derived_data/rxc_tree_profile/t2r_r_version_check.csv
here <- dirname(normalizePath(sub('--file=', '',
  grep('--file=', commandArgs(FALSE), value = TRUE))))
out <- file.path(here, '..', '..', 'data', 'derived_data',
  'rxc_tree_profile')
o2 <- Sys.getenv('FISHER_O2_LIB')
stopifnot(nzchar(o2))
cpp <- get('.rxc_tree_dp_cpp',
  asNamespace(loadNamespace('fisherexacttestrx2', lib.loc = o2)))
Sys.setenv(PKG_CXXFLAGS = '-O2')
cache <- file.path(tempdir(), 'build')
Rcpp::sourceCpp(file.path(here, 't2x_cand_count.cpp'), cacheDir = cache)
Rcpp::sourceCpp(file.path(here, 't2r_all.cpp'), cacheDir = cache)
source(file.path(here, '..', '..', '..', 'R', 'rxc_tree_dp.R'))
source(file.path(here, 't2x_tables.R'))
all <- c(check, smallp, sparse, fixed, keep(grid, c('small', 'mid')))
all <- all[!duplicated(names(all))]
shared <- c('nodes', 'children', 'descents', 'lastcol')
res <- list()
for (nm in names(all)) {
  x <- as_int(all[[nm]])
  t_cpp <- system.time(p_cpp <- cpp(x))[['elapsed']]
  if (t_cpp > 0.001) next
  t_r <- system.time(b <- .rxc_tree_dp(x, stats = TRUE))[['elapsed']]
  cnt <- t2x_cand_count(x)
  res[[nm]] <- data.frame(table = nm, m = nrow(x), c = ncol(x), n = sum(x),
    p_cpp = p_cpp, rel_diff = abs(p_cpp - b$p) / p_cpp,
    same_counters = all(cnt[shared] == b$counts[shared]),
    same_bits = identical(p_cpp, t2r_all(x)),
    nodes = b$counts[['nodes']], lastcol = b$counts[['lastcol']],
    fisher = if (nm %in% names(check)) abs(b$p -
      fisher.test(x, workspace = 2e8)$p.value) else NA, seconds_r = t_r)
}
res <- do.call(rbind, res)
write.csv(res, file.path(out, 't2r_r_version_check.csv'), row.names = FALSE)
cat(sprintf(paste0('%d of %d tables run; max relative difference R vs C++ ',
  '%.1e; counters equal on %d; package equals t2r_all bitwise on %d; ',
  'max |p - fisher.test| %.1e (%d tables); slowest R run %.2f s\n'),
  nrow(res), length(all), max(res$rel_diff), sum(res$same_counters),
  sum(res$same_bits), max(res$fisher, na.rm = TRUE),
  sum(!is.na(res$fisher)), max(res$seconds_r)))
print(table(shape = sprintf('%dx%d', res$m, res$c)))
refused <- function(x) inherits(tryCatch(.rxc_tree_dp(x),
  error = function(e) e), 'error')
stopifnot(max(res$rel_diff) < 1e-10, all(res$same_counters),
  all(res$same_bits), max(res$fisher, na.rm = TRUE) < 1e-10,
  refused(matrix(c(1, NA, 2, 3), 2)), refused(matrix(c(1, -1, 2, 3), 2)),
  refused(matrix(c(1.5, 1, 2, 3), 2)), refused(1:4),
  refused(matrix(1:3, 1)), .rxc_tree_dp(matrix(0, 3, 3)) == 1,
  .rxc_tree_dp(matrix(c(1, 2, 3, 4), 2)) > 0)
cat('refused: NA, negative, non-integer, non-matrix, one row\n')

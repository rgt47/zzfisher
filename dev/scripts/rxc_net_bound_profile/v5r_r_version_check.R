## The pure R version of version 5 (R/rxc_net_bound2.R, sourced from
## the working tree) against the C++ kernel of the installed package:
## p-values and per-layer counters (states built and reached, classes
## after merging, classes carried) on the check, small-p and wide
## tables and a sample of the grid, and p-values against fisher.test()
## on the 90 check tables. Tables on which the R version would take
## long (C++ over 2 ms) are skipped. Also checks the refused inputs.
##
## usage: FISHER_O2_LIB=<lib> Rscript v5r_r_version_check.R
## Output: analysis/data/derived_data/rxc_net_bound_profile/
##   v5r_r_version_check.csv
here <- dirname(normalizePath(sub('--file=', '',
  grep('--file=', commandArgs(FALSE), value = TRUE))))
out <- file.path(here, '..', '..', 'data', 'derived_data',
  'rxc_net_bound_profile')
o2 <- Sys.getenv('FISHER_O2_LIB')
stopifnot(nzchar(o2))
cpp <- get('.rxc_net_bound2_cpp',
  asNamespace(loadNamespace('fisherexacttestrx2', lib.loc = o2)))
source(file.path(here, '..', '..', '..', 'R', 'rxc_net_bound2.R'))
source(file.path(here, 'v5x_tables.R'))
all <- c(check, smallp, wide, grid)
res <- list()
for (nm in names(all)) {
  x <- as_int(all[[nm]])
  t_cpp <- system.time(a <- cpp(x, stats = TRUE))[['elapsed']]
  if (t_cpp > 0.002) next
  t_r <- system.time(b <- .rxc_net_bound2(x, stats = TRUE))[['elapsed']]
  same <- is.null(a$layers) || isTRUE(all.equal(as.matrix(a$layers),
    as.matrix(b$layers), tolerance = 0, check.attributes = FALSE))
  res[[nm]] <- data.frame(table = nm, m = nrow(x), c = ncol(x), n = sum(x),
    p_cpp = a$p, rel_diff = abs(a$p - b$p) / a$p, same_counters = same,
    fisher = if (nm %in% names(check)) abs(b$p -
      fisher.test(x, workspace = 2e8)$p.value) else NA, seconds_r = t_r)
}
res <- do.call(rbind, res)
write.csv(res, file.path(out, 'v5r_r_version_check.csv'), row.names = FALSE)
cat(sprintf(paste0('%d of %d tables run; max relative difference R vs C++ ',
  '%.1e; counters equal on %d; max |p - fisher.test| %.1e (%d tables); ',
  'slowest R run %.2f s\n'), nrow(res), length(all), max(res$rel_diff),
  sum(res$same_counters), max(res$fisher, na.rm = TRUE),
  sum(!is.na(res$fisher)), max(res$seconds_r)))
refused <- function(x) inherits(tryCatch(.rxc_net_bound2(x),
  error = function(e) e), 'error')
stopifnot(max(res$rel_diff) < 1e-10, all(res$same_counters),
  max(res$fisher, na.rm = TRUE) < 1e-10,
  refused(matrix(c(1, NA, 2, 3), 2)), refused(matrix(c(1, -1, 2, 3), 2)),
  refused(matrix(c(1.5, 1, 2, 3), 2)), refused(1:4),
  .rxc_net_bound2(matrix(0, 3, 3)) == 1,
  abs(.rxc_net_bound2(diag(1, 70)) - 1) < 1e-9)   # no 64-bit key limit
cat('refused: NA, negative, non-integer, non-matrix; diag(1, 70) accepted\n')

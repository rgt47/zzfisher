## Fills classified by the candidate (v5x_candcount.cpp) against the
## current kernel (v5x_count.cpp) on the grid: how many complete fills
## group settlement removes, and how many all-added fills remain.
## usage: Rscript v5x_counts2.R
## Output: analysis/data/derived_data/rxc_net_bound_profile/v5x_counts2.csv
here <- dirname(normalizePath(sub('--file=', '',
  grep('--file=', commandArgs(FALSE), value = TRUE))))
out <- file.path(here, '..', '..', 'data', 'derived_data',
  'rxc_net_bound_profile')
Sys.setenv(PKG_CXXFLAGS = '-O2')
for (f in c('v5x_count.cpp', 'v5x_candcount.cpp')) Rcpp::sourceCpp(
  file.path(here, f), cacheDir = file.path(tempdir(), 'build'))
source(file.path(here, 'v5x_tables.R'))
res <- do.call(rbind, lapply(names(grid), function(nm) {
  x <- as_int(grid[[nm]])
  a <- v5x_count_raw(x, stats = TRUE); b <- v5x_candcount(x, stats = TRUE)
  data.frame(table = nm, short = min(dim(x)), long = max(dim(x)),
    fills_base = a$counts[['fills']], alladd_base = a$counts[['all_add']],
    built_base = sum(a$layers$built), fills = b$counts[['fills']],
    alladd = b$counts[['all_add']], groups = b$counts[['groups']],
    built = sum(b$layers$built))
}))
write.csv(res, file.path(out, 'v5x_counts2.csv'), row.names = FALSE)
f <- function(d) round(c(n = nrow(d), fills_kept = sum(d$fills) /
  sum(d$fills_base), alladd_base = sum(d$alladd_base) / sum(d$fills_base),
  alladd_left = sum(d$alladd) / sum(d$fills_base),
  built_kept = sum(d$built) / sum(d$built_base)), 3)
print(rbind(t(sapply(split(res, res$short), f)), all = f(res)))

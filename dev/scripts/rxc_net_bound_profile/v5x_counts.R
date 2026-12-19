## Work counters of version 5 (v5x_count.cpp) on the profiling and
## grid tables: transitions above the last two columns by outcome,
## nodes of the two-column search, backward-pass iterations, states
## built and reached. Counters are free of timing noise.
##
## usage: Rscript v5x_counts.R
## Output: analysis/data/derived_data/rxc_net_bound_profile/v5x_counts.csv
here <- dirname(normalizePath(sub('--file=', '',
  grep('--file=', commandArgs(FALSE), value = TRUE))))
out <- file.path(here, '..', '..', 'data', 'derived_data',
  'rxc_net_bound_profile')
Sys.setenv(PKG_CXXFLAGS = '-O2')
Rcpp::sourceCpp(file.path(here, 'v5x_count.cpp'),
  cacheDir = file.path(tempdir(), 'build'))
source(file.path(here, 'v5x_tables.R'))
all <- c(prof, grid)
res <- do.call(rbind, lapply(names(all), function(nm) {
  x <- as_int(all[[nm]])
  s <- v5x_count_raw(x, stats = TRUE)
  L <- s$layers
  data.frame(table = nm, m = nrow(x), c = ncol(x), n = sum(x),
    short = min(dim(x)), long = max(dim(x)), t(s$counts),
    built = sum(L$built), reached = sum(L$reached),
    classes = sum(L$classes))
}))
write.csv(res, file.path(out, 'v5x_counts.csv'), row.names = FALSE)
g <- res[grepl('^g', res$table), ]
agg <- function(d) round(c(n = nrow(d), fills = median(d$fills),
  add = sum(d$all_add) / sum(d$fills), drop = sum(d$all_drop) / sum(d$fills),
  split = sum(d$split) / sum(d$fills), carry = sum(d$carry) / sum(d$fills),
  built = median(d$built), reached = median(d$reached),
  fnodes = median(d$finish_nodes), fleaf_share = sum(d$finish_leaves) /
    sum(d$finish_nodes), bcells = median(d$backward_cells)), 2)
cat('grid tables by shorter side (shares are of all transitions)\n')
print(t(sapply(split(g, g$short), agg)))
cat('grid, shorter side 3, by number of columns\n')
g3 <- g[g$short == 3, ]
print(t(sapply(split(g3, g3$long), agg)))

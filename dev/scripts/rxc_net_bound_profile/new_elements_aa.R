## Control for new_elements_time.R: on the unflipped tables where the
## new kernel looked slowest, times old, a second call path to old
## (old2, identical code), and new, 2001 interleaved runs each, so the
## spread between old and old2 measures timing noise.
## Output: derived_data/rxc_net_bound_profile/new_elements_aa.csv
here <- dirname(normalizePath(sub('--file=', '',
  grep('--file=', commandArgs(FALSE), value = TRUE))))
root <- normalizePath(file.path(here, '..', '..', '..'))
out <- file.path(root, 'analysis', 'data', 'derived_data',
  'rxc_net_bound_profile')
suppressMessages(library(microbenchmark))
Sys.setenv(PKG_CXXFLAGS = '-O2')
cache <- file.path(tempdir(), 'build')
old_src <- system2('git', c('-C', root, 'show',
  '92333d3:src/rxc_net_bound2.cpp'), stdout = TRUE)
old_src <- sub('name = ".rxc_net_bound2_cpp"', 'name = "old_nettree"',
  sub('SEXP rxc_net_bound2_cpp\\(', 'SEXP old_nettree_cpp(', old_src))
old_file <- file.path(tempdir(), 'old_nettree.cpp')
writeLines(old_src, old_file)
Rcpp::sourceCpp(old_file, cacheDir = cache)
Rcpp::sourceCpp(file.path(root, 'src', 'rxc_net_bound2.cpp'),
  cacheDir = cache)
source(file.path(here, 'v5x_tables.R'))
d <- read.csv(file.path(out, 'new_elements_time.csv'))
d <- d[d$set %in% c('grid', 'held') & !d$flipped, ]
d <- head(d[order(-d$new / d$old), ], 20)
all <- c(grid, held)
old2 <- function(x) old_nettree(x)
set.seed(20261218L)
res <- list()
for (nm in d$table) {
  x <- as_int(all[[nm]])
  mb <- microbenchmark(old = old_nettree(x), old2 = old2(x),
    new = .rxc_net_bound2_cpp(x), times = 2001L,
    control = list(order = 'random'))
  m <- tapply(mb$time, mb$expr, median) / 1e3
  res[[nm]] <- data.frame(table = nm, old = m[['old']], old2 = m[['old2']],
    new = m[['new']])
}
res <- do.call(rbind, res)
write.csv(res, file.path(out, 'new_elements_aa.csv'), row.names = FALSE)
cat(sprintf('old2/old median %.3f [%.2f, %.2f];  new/old median %.3f [%.2f, %.2f]\n',
  median(res$old2 / res$old), min(res$old2 / res$old), max(res$old2 / res$old),
  median(res$new / res$old), min(res$new / res$old), max(res$new / res$old)))
cat('load:', system2('sysctl', c('-n', 'vm.loadavg'), stdout = TRUE), '\n')

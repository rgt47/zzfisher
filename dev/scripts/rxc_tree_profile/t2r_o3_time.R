## -O3 against -O2 for the unchanged kernel: t2r_base.cpp is built at
## -O2 (as R builds packages here) and t2r_o3.cpp, the same source
## under another export name, at -O3 through a temporary user
## Makevars. Paired timing on the small and mid tables of the grid and
## sparse sets; medians.
## usage: Rscript t2r_o3_time.R
## Output: derived_data/rxc_tree_profile/t2r_time_o3.csv
here <- dirname(normalizePath(sub('--file=', '',
  grep('--file=', commandArgs(FALSE), value = TRUE))))
out <- file.path(here, '..', '..', 'data', 'derived_data',
  'rxc_tree_profile')
suppressMessages(library(microbenchmark))
cache <- file.path(tempdir(), 'build')
Rcpp::sourceCpp(file.path(here, 't2r_base.cpp'), cacheDir = cache)
mk <- tempfile('Makevars')
writeLines(c('CXX20FLAGS = -falign-functions=64 -Wall -g -O3',
  'CXX17FLAGS = -falign-functions=64 -Wall -g -O3',
  'CXXFLAGS = -falign-functions=64 -Wall -g -O3'), mk)
Sys.setenv(R_MAKEVARS_USER = mk)
## the compile line is printed; it must show -O3 and no -O2
Rcpp::sourceCpp(file.path(here, 't2r_o3.cpp'), cacheDir = cache,
  showOutput = TRUE)
Sys.unsetenv('R_MAKEVARS_USER')
source(file.path(here, 't2x_tables.R'))
all <- c(keep(grid, c('small', 'mid')), sparse)
res <- do.call(rbind, lapply(names(all), function(nm) {
  x <- as_int(all[[nm]])
  stopifnot(t2r_base(x) == t2r_o3(x))
  nt <- if (system.time(t2r_base(x))[['elapsed']] > 0.002) 21L else 201L
  mb <- suppressWarnings(microbenchmark(base = t2r_base(x), o3 = t2r_o3(x),
    times = nt, control = list(order = 'random')))
  data.frame(table = nm, size = size_of(x),
    t(tapply(mb$time, mb$expr, median) / 1e3))
}))
write.csv(res, file.path(out, 't2r_time_o3.csv'), row.names = FALSE)
q <- res$o3 / res$base
cat(sprintf('%d tables: -O3 / -O2 median %.3f, range %.3f to %.3f\n',
  nrow(res), median(q), min(q), max(q)))
print(round(tapply(q, res$size, median), 3))

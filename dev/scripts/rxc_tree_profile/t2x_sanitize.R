## Runs one tree kernel snapshot under a sanitizer on the check set,
## the small tables of the grid, sparse and held-out sets and the
## small-p tables, and on inputs that must be refused.
## usage: SAN=undefined Rscript t2x_sanitize.R <file.cpp> <export>
##   For SAN=address preload the ASan runtime and run R's binary
##   directly (see rxc_net_bound_profile/v5r_sanitize.R), with
##   T2X_HERE set to this folder.
args <- commandArgs(TRUE)
here <- Sys.getenv('T2X_HERE', dirname(normalizePath(sub('--file=', '',
  grep('--file=', commandArgs(FALSE), value = TRUE)))))
san <- Sys.getenv('SAN', 'undefined')
Sys.setenv(PKG_CXXFLAGS = paste0('-O1 -g -fno-omit-frame-pointer ',
  '-fsanitize=', san), PKG_LIBS = paste0('-fsanitize=', san))
Rcpp::sourceCpp(file.path(here, args[1]),
  cacheDir = file.path(tempdir(), 'san'))
k <- get(args[2])
source(file.path(here, 't2x_tables.R'))
slow <- c('tied_5x5', 'tied_6x5', 'tied_6x6', 'tied_7x5')
all <- c(check[!grepl(paste(slow, collapse = '|'), names(check))],
  keep(grid, 'small'), sparse, sparse2, big33, smallp)
for (x in all) k(as_int(x))
bad <- list(na = matrix(c(1L, NA, 2L, 3L), 2),
  neg = matrix(c(1L, -1L, 2L, 3L), 2), one_row = matrix(1:3, 1),
  bigtot = matrix(c(2000000000L, 2000000000L, 1L, 1L, 1L, 1L), 2))
if (nzchar(Sys.getenv('T2X_NO_BIGTOT'))) bad$bigtot <- NULL
out <- sapply(bad, function(x) tryCatch(format(k(x)),
  error = function(e) 'refused'))
cat('ran', length(all), 'tables under', san, 'with no report above;',
  paste(names(out), out, collapse = ', '), '\n')

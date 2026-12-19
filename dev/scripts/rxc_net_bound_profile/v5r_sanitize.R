## Runs one kernel snapshot under a sanitizer on the check, grid,
## small-p and wide tables and on inputs that must be refused.
## usage: SAN=undefined Rscript v5r_sanitize.R <file.cpp> <export>
##   For SAN=address the ASan runtime must be preloaded and R's binary
##   run directly, for example on macOS:
##   SAN=address DYLD_INSERT_LIBRARIES=$(clang++ \
##     -print-file-name=libclang_rt.asan_osx_dynamic.dylib) \
##     ASAN_OPTIONS=detect_leaks=0:detect_container_overflow=0 \
##     R_HOME=$(R RHOME) $(R RHOME)/bin/exec/R --no-echo --no-restore \
##     --file=v5r_sanitize.R --args <file.cpp> <export>
args <- commandArgs(TRUE)
here <- Sys.getenv('V5R_HERE', dirname(normalizePath(sub('--file=', '',
  grep('--file=', commandArgs(FALSE), value = TRUE)))))
san <- Sys.getenv('SAN', 'undefined')
Sys.setenv(PKG_CXXFLAGS = paste0('-O1 -g -fno-omit-frame-pointer ',
  '-fsanitize=', san), PKG_LIBS = paste0('-fsanitize=', san))
Rcpp::sourceCpp(file.path(here, args[1]),
  cacheDir = file.path(tempdir(), 'san'))
k <- get(args[2])
source(file.path(here, 'v5x_tables.R'))
all <- c(check, grid, smallp, wide)
for (x in all) k(as_int(x))
bad <- list(oversize = diag(1L, 70), na = matrix(c(1L, NA, 2L, 3L), 2),
  neg = matrix(c(1L, -1L, 2L, 3L), 2),
  bigtot = matrix(c(2000000000L, 2000000000L, 1L, 1L, 1L, 1L), 2))
out <- sapply(bad, function(x) tryCatch(format(k(x)),
  error = function(e) 'refused'))
cat('ran', length(all), 'tables under', san, 'with no report;',
  paste(names(out), out, collapse = ', '), '\n')

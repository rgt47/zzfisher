# check_fexact_workspace.R
#
# Does FEXACT's time on a small table grow with its workspace, and is
# that what differs between machines? FEXACT on a 3 x 3 table at
# several workspace sizes, and the test routine touch_alloc
# (fork_touch.cpp) at the matching buffer sizes, each the median of
# 20 calls, seven repeats, in a PSOCK worker that never forks. The
# worker inherits the environment, so a run under glibc settings such
# as MALLOC_MMAP_THRESHOLD_ measures their effect.
#
# usage: Rscript analysis/scripts/timing/check_fexact_workspace.R <tag>
# Output: analysis/data/derived_data/fexact_workspace_<tag>.csv

tag <- commandArgs(TRUE)[1]
stopifnot(!is.na(tag))
suppressMessages(library(parallel))
here <- dirname(normalizePath(sub('--file=', '',
  grep('--file=', commandArgs(FALSE), value = TRUE))))
src <- file.path(here, 'fork_touch.cpp')
cache <- file.path(tempdir(), 'wsbuild')
Sys.setenv(PKG_CXXFLAGS = '-O2')
Rcpp::sourceCpp(src, cacheDir = cache)
w <- makePSOCKcluster(1)
invisible(clusterCall(w, function(src, cache) {
  Sys.setenv(PKG_CXXFLAGS = '-O2')
  suppressMessages(Rcpp::sourceCpp(src, cacheDir = cache))
  NULL
}, src, cache))
x3 <- matrix(c(2L, 0L, 1L, 1L, 3L, 1L, 1L, 0L, 3L), 3)
ws <- c(2e4, 2e5, 2e6, 2e7)
run <- function(what, ws) clusterCall(w, function(what, ws, x3) {
  cf <- stats:::C_Fexact
  # FEXACT's double buffer: iwkmax / 2 doubles, iwkmax = workspace
  bytes <- 8 * (2 * (ws %/% 2)) / 2
  f <- switch(what,
    fexact = function() .Call(cf, x3, c(-1, 100, 0), ws, 30L),
    alloc = function() touch_alloc(bytes))
  f()
  stats::median(microbenchmark::microbenchmark(f(), times = 20L)$time) / 1e3
}, what, ws, x3)[[1]]
res <- list()
for (rep in 1:7) for (v in ws) for (what in c('fexact', 'alloc')) {
  res[[length(res) + 1L]] <- data.frame(tag = tag, what = what,
    workspace = v, bytes = 8 * v / 2, us = run(what, v))
}
stopCluster(w)
res <- do.call(rbind, res)
out <- file.path(here, '..', '..', 'data', 'derived_data')
write.csv(res, file.path(out, sprintf('fexact_workspace_%s.csv', tag)),
  row.names = FALSE)
print(round(with(res, tapply(us, list(what, workspace), stats::median)), 2))

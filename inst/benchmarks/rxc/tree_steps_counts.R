## What group settlement removes: complete column fills passed to
## classification and states built, in net_tree with settlement on and
## off (nettree_switch.cpp, two-column finish on in both), on the 200
## random tables of v5x_tables.R. Counts do not depend on the machine.
## usage: Rscript tree_steps_counts.R
## Output (folder $ZZFISHER_BENCH_OUT, default results/ here):
##   tree_steps_counts.csv
here <- dirname(normalizePath(sub('--file=', '',
  grep('--file=', commandArgs(FALSE), value = TRUE))))
out <- Sys.getenv('ZZFISHER_BENCH_OUT', file.path(here, 'results'))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
Sys.setenv(PKG_CXXFLAGS = '-O2')
Rcpp::sourceCpp(file.path(here, 'nettree_switch.cpp'),
  cacheDir = file.path(tempdir(), 'build'))
source(file.path(here, 'v5x_tables.R'))
res <- do.call(rbind, lapply(names(grid), function(nm) {
  x <- as_int(grid[[nm]])
  off <- nettree_switch(x, settle = FALSE, finish = TRUE, stats = TRUE)
  on <- nettree_switch(x, settle = TRUE, finish = TRUE, stats = TRUE)
  stopifnot(abs(on$p - off$p) / off$p < 1e-12)
  data.frame(table = nm, short = min(dim(x)), long = max(dim(x)),
    fills_base = sum(off$layers$fills), built_base = sum(off$layers$built),
    fills = sum(on$layers$fills), built = sum(on$layers$built))
}))
write.csv(res, file.path(out, 'tree_steps_counts.csv'), row.names = FALSE)
f <- function(d) round(c(n = nrow(d),
  fills_kept = sum(d$fills) / sum(d$fills_base),
  built_kept = sum(d$built) / sum(d$built_base)), 3)
print(rbind(t(sapply(split(res, res$short), f)), all = f(res)))

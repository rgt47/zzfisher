## Per-call floor: the tree, version 5 and FEXACT on tables with almost
## no work, against an exported function that does nothing.
## usage: Rscript t2x_floor.R [name=file.cpp:export ...]
## Output: derived_data/rxc_tree_profile/t2x_floor[_<names>].csv
args <- commandArgs(TRUE)
source(file.path(dirname(normalizePath(sub('--file=', '', grep('--file=',
  commandArgs(FALSE), value = TRUE)))), 't2x_common.R'))
suppressMessages(library(microbenchmark))
build(file.path(here, 't2x_noop.cpp'))
kern <- parse_vars(args)
for (k in names(kern)) assign(paste0('k_', k), kern[[k]])
tabs <- list(id3 = diag(1L, 3), ones3 = matrix(1L, 3, 3),
  twos3 = matrix(2L, 3, 3), id4 = diag(1L, 4), ones34 = matrix(1L, 3, 4),
  big3 = matrix(c(30L, 5L, 2L, 4L, 25L, 6L, 3L, 7L, 28L), 3))
res <- list()
for (nm in names(tabs)) {
  x <- tabs[[nm]]; ws <- ws_of(x)
  ex <- c(list(noop = quote(t2x_noop(x)), noop_rng = quote(t2x_noop_rng(x)),
    fexact = quote(fx(x, ws)), v5 = quote(k_v5(x)), base = quote(k_base(x))),
    lapply(names(kern), function(k) call(paste0('k_', k), quote(x))))
  names(ex)[-(1:5)] <- names(kern)
  mb <- microbenchmark(list = ex, times = 2001L,
    control = list(order = 'random'))
  res[[nm]] <- data.frame(table = nm, n = sum(x),
    t(round(tapply(mb$time, mb$expr, median) / 1e3, 3)))
}
res <- do.call(rbind, res); rownames(res) <- NULL
write.csv(res, file.path(out, sprintf('t2x_floor%s.csv',
  if (length(kern)) paste0('_', paste(names(kern), collapse = '_')) else '')),
  row.names = FALSE)
print(res)

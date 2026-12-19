## Why the two stored tree-versus-FEXACT benchmarks disagree on 3 x 3
## and 3 x 4 tables. Each table of both families is timed under both
## protocols:
##   A  interleaved: FEXACT and the tree in one microbenchmark call,
##      random order, 201 replicates (tree_grid.R, t2x_time.R)
##   B  separate: each routine in its own microbenchmark call of 15
##      replicates through a closure f() (benchmark_rxc_tree_dp_fexact.R)
## Protocol B is run with microbenchmark's default warm-up, as stored,
## and again with 500 replicates to separate replicate count from the
## rest.
##
## usage: Rscript t2x_protocol.R
## Output: derived_data/rxc_tree_profile/t2x_protocol.csv
source(file.path(dirname(normalizePath(sub('--file=', '', grep('--file=',
  commandArgs(FALSE), value = TRUE)))), 't2x_common.R'))
suppressMessages(library(microbenchmark))
tabs <- c(grid = keep(grid, 'small'), sparse = keep(sparse, 'small'))
tabs <- tabs[sapply(tabs, size_of) %in% c('3x3', '3x4')]
sep <- function(f, reps) median(microbenchmark(f(), times = reps)$time) / 1e3
res <- list()
for (nm in names(tabs)) {
  x <- as_int(tabs[[nm]]); ws <- ws_of(x)
  mb <- microbenchmark(fexact = fx(x, ws), tree = k_base(x), times = 201L,
    control = list(order = 'random'))
  a <- tapply(mb$time, mb$expr, median) / 1e3
  res[[nm]] <- data.frame(table = nm, family = sub('\\..*', '', nm),
    size = size_of(x), n = sum(x),
    a_fx = a[['fexact']], a_tree = a[['tree']],
    b15_fx = sep(function() fx(x, ws), 15L),
    b15_tree = sep(function() k_base(x), 15L),
    b500_fx = sep(function() fx(x, ws), 500L),
    b500_tree = sep(function() k_base(x), 500L))
}
res <- do.call(rbind, res); rownames(res) <- NULL
write.csv(res, file.path(out, 't2x_protocol.csv'), row.names = FALSE)
f <- function(d) round(c(n = nrow(d), fx_A = median(d$a_fx),
  fx_B15 = median(d$b15_fx), fx_B500 = median(d$b500_fx),
  tree_A = median(d$a_tree), tree_B15 = median(d$b15_tree),
  tree_B500 = median(d$b500_tree),
  ratio_A = median(d$a_tree / d$a_fx),
  ratio_B15 = median(d$b15_tree / d$b15_fx),
  ratio_B500 = median(d$b500_tree / d$b500_fx)), 2)
print(t(sapply(split(res, list(res$family, res$size)), f)))

## Ceiling of an exact solver for the last two free columns (plan step
## 7): on tables with four or more columns in the kernel's orientation,
## the share of subtrees starting column c - 3 that are wholly in S or
## wholly in U, and the share of all work that lies inside them.
## usage: Rscript t2x_pure.R
## Output: derived_data/rxc_tree_profile/t2x_pure.csv
source(file.path(dirname(normalizePath(sub('--file=', '', grep('--file=',
  commandArgs(FALSE), value = TRUE)))), 't2x_common.R'))
build(file.path(here, 't2x_pure.cpp'))
tabs <- c(grid = keep(grid, c('small', 'mid')), sparse = sparse)
res <- list()
for (nm in names(tabs)) {
  x <- as_int(tabs[[nm]]); r <- t2x_pure(x)
  if (r$c < 5) next    # column c - 3 must not be the first column
  res[[nm]] <- data.frame(table = nm, size = size_of(x), km = r$m,
    kc = r$c, t(r$pure))
}
res <- do.call(rbind, res); rownames(res) <- NULL
write.csv(res, file.path(out, 't2x_pure.csv'), row.names = FALSE)
print(t(sapply(split(res, res$size), function(d) round(c(n = nrow(d),
  starts = median(d$starts),
  pure_share = sum(d$pure_S + d$pure_U) / sum(d$starts),
  work_under_starts = sum(d$work) / sum(d$all_work),
  work_in_pure = sum(d$pure_work) / sum(d$all_work)), 3))))
cat('orientation (kernel rows x columns) of all tables with >= 4 columns:\n')
all <- do.call(rbind, lapply(names(tabs), function(nm) {
  r <- t2x_pure(as_int(tabs[[nm]])); data.frame(size = size_of(tabs[[nm]]),
    o = sprintf('%dx%d', r$m, r$c)) }))
print(table(all$size, all$o))

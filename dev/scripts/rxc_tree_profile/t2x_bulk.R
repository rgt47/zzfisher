## How often the lower-bound (BULK) test above the last free column
## decides a child, by table set. Counters of t2x_count.cpp.
## usage: Rscript t2x_bulk.R
## Output: derived_data/rxc_tree_profile/t2x_bulk.csv
source(file.path(dirname(normalizePath(sub('--file=', '', grep('--file=',
  commandArgs(FALSE), value = TRUE)))), 't2x_common.R'))
build(file.path(here, 't2x_count.cpp'))
e <- new.env(); e$here <- file.path(here, '..', 'rxc_net_bound_profile')
sys.source(file.path(e$here, 'v5x_tables.R'), envir = e)
sets <- list(grid = keep(grid, c('small', 'mid')), sparse = sparse,
  fresh = keep(fresh, c('small', 'mid')), check = check, wide = e$wide,
  fixed = fixed[setdiff(names(fixed), c('mp3', 'mp4', 'mp5'))])
res <- list()
for (sn in names(sets)) for (nm in names(sets[[sn]])) {
  x <- as_int(sets[[sn]][[nm]]); r <- t2x_count(x)
  res[[length(res) + 1L]] <- data.frame(set = sn, table = nm,
    size = size_of(x), km = r$m, kc = r$c, t(r$counts))
}
res <- do.call(rbind, res)
write.csv(res, file.path(out, 't2x_bulk.csv'), row.names = FALSE)
print(t(sapply(split(res, res$set), function(d) c(tables = nrow(d),
  children = sum(d$children), bulk_U = sum(d$bulk_U),
  tables_with_bulk = sum(d$bulk_U > 0), m2_tables = sum(d$km == 2)))))
print(res[res$bulk_U > 0, c('set', 'table', 'km', 'kc', 'children',
  'descents', 'bulk_U')])

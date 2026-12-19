## Node counts of the candidate (t2x_cand_count.cpp) against the
## unchanged kernel (t2x_count.cpp): nodes, children scanned, descents
## and last-column visits must agree, except for the children that the
## removed lower-bound test decided (bulk_U in the base).
## usage: Rscript t2x_nodes.R
## Output: derived_data/rxc_tree_profile/t2x_nodes.csv
source(file.path(dirname(normalizePath(sub('--file=', '', grep('--file=',
  commandArgs(FALSE), value = TRUE)))), 't2x_common.R'))
build(file.path(here, 't2x_count.cpp'))
build(file.path(here, 't2x_cand_count.cpp'))
tabs <- c(grid = keep(grid, c('small', 'mid')), sparse = sparse,
  fixed = fixed)
res <- list()
for (nm in names(tabs)) {
  x <- as_int(tabs[[nm]]); b <- t2x_count(x)$counts; k <- t2x_cand_count(x)
  res[[nm]] <- data.frame(table = nm, size = size_of(x),
    nodes_base = b[['nodes']], nodes = k[['nodes']],
    children_base = b[['children']], children = k[['children']],
    desc_base = b[['descents']], desc = k[['descents']],
    lc_base = b[['lastcol']], lc = k[['lastcol']], bulk_base = b[['bulk_U']])
}
res <- do.call(rbind, res); rownames(res) <- NULL
write.csv(res, file.path(out, 't2x_nodes.csv'), row.names = FALSE)
same <- with(res, nodes == nodes_base & children == children_base &
  desc == desc_base & lc == lc_base)
cat(sprintf('%d tables; identical counts on %d; tables with a base bulk decision: %d\n',
  nrow(res), sum(same), sum(res$bulk_base > 0)))
print(res[!same, ])

# Writes the tables sent to SAS for the exact G² check, in long form
# (table, row, col, count), to
# analysis/data/derived_data/g2_prototype/sas_tables_long.csv.
# Tables: the 51 profiling tables and the first 30 grid tables of
# v5x_tables.R.

here <- 'analysis/scripts/rxc_net_bound_profile'
out_dir <- 'analysis/data/derived_data/g2_prototype'
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
source(file.path(here, 'v5x_tables.R'))
tabs <- c(prof, grid[1:30])
long <- do.call(rbind, lapply(seq_along(tabs), function(t) {
  x <- tabs[[t]]
  data.frame(table = names(tabs)[t], row = as.vector(row(x)),
    col = as.vector(col(x)), count = as.vector(x))
}))
write.csv(long, file.path(out_dir, 'sas_tables_long.csv'), row.names = FALSE)
cat(length(tabs), 'tables,', nrow(long), 'cells\n')

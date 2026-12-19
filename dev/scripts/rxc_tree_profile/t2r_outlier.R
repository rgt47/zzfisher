## Retimes single tables that looked anomalous in t2r_time_r3.csv,
## three times each, 1,001 replicates, all review snapshots.
## usage: Rscript t2r_outlier.R
## Output: derived_data/rxc_tree_profile/t2r_outlier.csv
source(file.path(dirname(normalizePath(sub('--file=', '', grep('--file=',
  commandArgs(FALSE), value = TRUE)))), 't2r_common.R'))
suppressMessages(library(microbenchmark))
for (v in c('dead', 'hot', 'lacc', 'intr', 'sort', 'all'))
  build(file.path(here, sprintf('t2r_%s.cpp', v)))
tabs <- list(b33_n100_1 = big33[['b33_n100_1']],
  free_4_4_30_3 = fresh[['g20261203_free_4_4_30_3']],
  b33_n100_3 = big33[['b33_n100_3']])
res <- list()
for (nm in names(tabs)) for (r in 1:3) {
  x <- as_int(tabs[[nm]])
  mb <- microbenchmark(base = t2r_base(x), dead = t2r_dead(x),
    hot = t2r_hot(x), lacc = t2r_lacc(x), intr = t2r_intr(x),
    sort = t2r_sort(x), all = t2r_all(x), times = 1001L,
    control = list(order = 'random'))
  res[[length(res) + 1L]] <- data.frame(table = nm, run = r,
    t(round(tapply(mb$time, mb$expr, median) / 1e3, 2)),
    base_q1 = round(quantile(mb$time[mb$expr == 'base'], 0.25) / 1e3, 2),
    base_q3 = round(quantile(mb$time[mb$expr == 'base'], 0.75) / 1e3, 2))
}
res <- do.call(rbind, res); rownames(res) <- NULL
write.csv(res, file.path(out, 't2r_outlier.csv'), row.names = FALSE)
print(res)
print(tabs$b33_n100_1)

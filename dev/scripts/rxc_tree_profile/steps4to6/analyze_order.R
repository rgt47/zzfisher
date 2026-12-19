a <- rbind(cbind(set = 'train', read.csv('order_time_train.csv')),
           cbind(set = 'holdout', read.csv('order_time_holdout.csv')))
a$asis <- 1
v <- setdiff(names(a), c('set', 'tab', 'm', 'c', 'n', 'asis_ms'))
gm <- function(x) exp(mean(log(x), na.rm = TRUE))
big <- a$asis_ms > 0.1
cat('tables', nrow(a), 'with asis > 0.1 ms', sum(big), '\n')
print(round(sapply(v, function(k) c(all = gm(a[[k]]), big = gm(a[big, k]),
  worst = max(a[big, k], na.rm = TRUE))), 3))
# Orientation rules, rows r, cols asc.
rule <- function(r, keep) {
  ifelse(keep(a$m, a$c), a[[paste0('n_', r, '_asc')]], a[[paste0('t_', r, '_asc')]])
}
for (r in c('asc', 'desc')) {
  for (nm in c('more_rows', 'more_cols')) {
    keep <- if (nm == 'more_rows') function(m, c) m >= c else function(m, c) m <= c
    x <- rule(r, keep)
    cat(sprintf('rows %s cols asc orient %s: gm all %.3f big %.3f worst big %.3f, best-of-12 gm big %.3f\n',
      r, nm, gm(x), gm(x[big]), max(x[big]),
      gm(apply(a[big, v], 1, min, na.rm = TRUE))))
  }
}
print(a[big, c('set','tab','m','c','asis_ms','n_asc_asc','n_desc_asc','t_asc_asc','t_desc_asc')], row.names = FALSE)

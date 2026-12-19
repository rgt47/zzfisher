# Compares SAS's exact LRCHI p-values (sas_lrchi.csv) with the
# prototype's (time_g2.csv). Prints the largest relative difference
# and the tables SAS did not finish within MAXTIME.

d <- 'analysis/data/derived_data/g2_prototype'
sas <- read.csv(file.path(d, 'sas_lrchi.csv'), na.strings = c('', '.'))
pro <- read.csv(file.path(d, 'time_g2.csv'))
x <- merge(sas, pro[, c('table', 'p_g2', 't_g2_v5')], by = 'table')
stopifnot(nrow(x) == nrow(sas))
done <- !is.na(x$p_sas)
x$rel <- abs(x$p_sas - x$p_g2) / x$p_g2
cat('tables:', nrow(x), ' SAS finished:', sum(done), '\n')
cat('max relative difference:', signif(max(x$rel[done]), 3), '\n')
print(x[order(-x$rel), c('table', 'p_sas', 'p_g2', 'rel')][1:5, ],
  digits = 15)
cat('not finished by SAS:\n')
print(x[!done, c('table', 'note', 'p_g2', 't_g2_v5')])

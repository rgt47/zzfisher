# Control for the SAS G² timings: SAS's exact Fisher test on the same
# tables. Checks SAS's Fisher p-values against fisher.test and puts
# SAS's Fisher and G² times side by side with the prototype's.

d <- 'analysis/data/derived_data/g2_prototype'
fis <- read.csv(file.path(d, 'sas_fisher_timed.csv'),
  na.strings = c('', '.'))
lr <- read.csv(file.path(d, 'sas_lrchi_timed.csv'),
  na.strings = c('', '.'))
pro <- read.csv(file.path(d, 'time_g2.csv'))
long <- read.csv(file.path(d, 'sas_tables_long.csv'))

p_r <- vapply(fis$table, function(nm) {
  x <- long[long$table == nm, ]
  tab <- xtabs(count ~ row + col, data = x)
  fisher.test(tab, workspace = 2e8)$p.value
}, numeric(1))
fis$p_r <- p_r
fis$rel <- abs(fis$p_sas_fisher - fis$p_r) / fis$p_r

x <- merge(fis, lr[, c('table', 'real_time_s')], by = 'table',
  suffixes = c('_fisher', '_lrchi'))
x <- merge(x, pro[, c('table', 't_g2_v5', 't_fisher')], by = 'table')
stopifnot(nrow(x) == nrow(fis))
cat('max relative difference, SAS Fisher vs fisher.test:',
  signif(max(x$rel), 3), '\n')
x$ratio_sas_lr_fis <- x$real_time_s_lrchi / x$real_time_s_fisher
print(x[, c('table', 'real_time_s_fisher', 'real_time_s_lrchi',
  'ratio_sas_lr_fis', 't_fisher', 't_g2_v5')], digits = 3)

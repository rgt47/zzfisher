## Paired summary of a v5r_time_<tag>.csv: per table group, the median
## of each variant's time over the unchanged kernel's, and the range
## of the per-table ratios.
## usage: Rscript v5r_summ.R <csv>
a <- commandArgs(TRUE)
r <- read.csv(a[1])
ks <- setdiff(names(r), c('table', 'm', 'c', 'n', 'short', 'fexact', 'base'))
grp <- ifelse(grepl('^mp_', r$table), 'classical', ifelse(grepl('^wide',
  r$table), 'wide', ifelse(r$short == 3, 'side 3', ifelse(r$short == 4,
  'side 4', 'side 5+'))))
f <- function(d) c(n = nrow(d), base_fx = median(d$base / d$fexact),
  sapply(ks, function(k) median(d[[k]] / d$base)))
cat('median of variant / base (paired); base_fx = base / FEXACT\n')
print(round(rbind(t(sapply(split(r, grp), f)), all = f(r)), 3))
cat('per-table range of variant / base\n')
print(round(sapply(ks, function(k) range(r[[k]] / r$base)), 3))
cat('tables over 1.05 of base:', sapply(ks, function(k)
  paste(k, sum(r[[k]] / r$base > 1.05))), '\n')

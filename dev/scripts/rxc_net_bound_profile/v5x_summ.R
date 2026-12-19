## Compact paired summary of a v5x_time_<tag>.csv: per table group,
## the median of each variant's time over the unchanged kernel's.
## usage: Rscript v5x_summ.R <csv>
a <- commandArgs(TRUE)
r <- read.csv(a[1])
ks <- setdiff(names(r), c('table', 'm', 'c', 'n', 'short', 'fexact', 'base'))
grp <- ifelse(grepl('^mp_', r$table), 'classical', ifelse(r$short == 3,
  paste0('side3 c=', pmin(pmax(r$m, r$c), 5), ifelse(pmax(r$m, r$c) >= 5, '+', '')),
  paste0('side', pmin(r$short, 5), ifelse(r$short >= 5, '+', ''))))
f <- function(d) c(n = nrow(d), base_fx = median(d$base / d$fexact),
  sapply(ks, function(k) median(d[[k]] / d$base)))
cat('median of variant / base (paired); base_fx = base / FEXACT\n')
print(round(rbind(t(sapply(split(r, grp), f)), all = f(r)), 3))
cat('faster than FEXACT: base', sum(r$base < r$fexact), sapply(ks, function(k)
  paste(k, sum(r[[k]] < r$fexact))), 'of', nrow(r), '\n')

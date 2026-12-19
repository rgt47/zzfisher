## Summary of v5x_time_lean.csv: version 4 (v4), the lean network
## kernel (lean), version 5 before the speedup study (base) and after
## it (v5new), each relative to raw FEXACT, and lean relative to v4.
## usage: Rscript v5x_lean_summ.R
here <- dirname(normalizePath(sub('--file=', '',
  grep('--file=', commandArgs(FALSE), value = TRUE))))
r <- read.csv(file.path(here, '..', '..', 'data', 'derived_data',
  'rxc_net_bound_profile', 'v5x_time_lean.csv'))
gm <- function(v) exp(mean(log(v)))
set <- ifelse(grepl('^mp_', r$table), 'classical', ifelse(grepl('^wide',
  r$table), 'wide', ifelse(grepl('^g', r$table), 'grid', 'profile')))
f <- function(d) round(c(n = nrow(d), lean_v4 = median(d$lean / d$v4),
  v4_fx = median(d$v4 / d$fexact), lean_fx = median(d$lean / d$fexact),
  lean_fx_gm = gm(d$lean / d$fexact), v5old_fx = median(d$base / d$fexact),
  v5new_fx = median(d$v5new / d$fexact), v4_faster = sum(d$v4 < d$fexact),
  lean_faster = sum(d$lean < d$fexact), v5new_faster = sum(d$v5new <
    d$fexact)), 2)
g <- r[set == 'grid', ]
cat('grid by shorter side\n')
print(rbind(t(sapply(split(g, g$short), f)), all = f(g)))
cat('grid total time / FEXACT: v4', round(sum(g$v4) / sum(g$fexact), 2),
  'lean', round(sum(g$lean) / sum(g$fexact), 2), 'v5new',
  round(sum(g$v5new) / sum(g$fexact), 2), '\n')
cat('other sets\n')
print(t(sapply(split(r[set != 'grid', ], set[set != 'grid']), f)))
cl <- r[set == 'classical', ]
print(cbind(cl['table'], round(cl[c('v4', 'lean', 'base', 'v5new')] /
  cl$fexact, 2)), row.names = FALSE)
cat('largest lean / v4 over all tables:', round(max(r$lean / r$v4), 3), '\n')

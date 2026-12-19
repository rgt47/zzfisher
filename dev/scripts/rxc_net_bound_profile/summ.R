here <- dirname(normalizePath(sub('--file=', '',
  grep('--file=', commandArgs(FALSE), value = TRUE))))
out <- file.path(here, '..', '..', 'data', 'derived_data',
  'rxc_net_bound_profile')
dir.create(out, showWarnings = FALSE)
r <- read.csv(file.path(out, 'counts_tables.csv'))
L <- read.csv(file.path(out, 'counts_layers.csv'))
options(width = 150)
print(r[, c('table', 'us_fexact', 'us_v4', 'ratio', 'built', 'reached',
  'fills', 'cls', 'carry')], digits = 3, row.names = FALSE)
cat('\nper-size median ratio and us\n')
r$size <- sub('_[0-9]+$', '', r$table)
print(aggregate(cbind(ratio, us_fexact, us_v4, fills) ~ size, r, median),
  digits = 3)
cat('\ncorrelation of log ratio with log fills:',
  cor(log(r$ratio), log(r$fills)), '\n')
cat('ns per fill (median), mp vs free\n')
r$ns_fill <- 1e3 * r$us_v4 / r$fills
print(tapply(r$ns_fill, r$kind, median))
r$ns_unit <- 1e3 * r$us_v4 / (r$fills + r$cls + r$carry)
print(tapply(r$ns_unit, r$kind, median))
cat('\nmp6 and free_3x3_3 layers\n')
print(L[L$table %in% c('mp_mp6', 'free_3x3_3', 'free_6x6_2'),
  c('table', 'layer', 'built', 'reached', 'cls_pre', 'cls_post', 'fills',
    'add', 'drop', 'carry', 'carry_xboth')], row.names = FALSE)
cat('\nfixed cost: us_v4 for tables with < 300 fills\n')
print(r[r$fills < 300, c('table', 'fills', 'us_v4', 'us_fexact')],
  row.names = FALSE)

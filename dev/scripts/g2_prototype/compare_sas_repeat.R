# Paper G, step 4: summary of sas_repeat.csv (SAS EXACT LRCHI and EXACT
# FISHER, repeated) against the package timings (time_g2_pkg.csv).
#
# SAS times are PROC FREQ alone, on SAS's shared server; package times
# are medians on the Mac. Ratios across the two machines are rough;
# the ratio of SAS's G^2 time to SAS's own Fisher time is not, since
# both come from the same server at nearly the same moment.
#
# usage (from the repository root):
#   Rscript analysis/scripts/g2_prototype/compare_sas_repeat.R

d <- 'analysis/data/derived_data/g2_prototype'
s <- read.csv(file.path(d, 'sas_repeat.csv'), na.strings = c('', '.'))
pk <- read.csv(file.path(d, 'time_g2_pkg.csv'))

s$capped <- grepl('maxtime', s$note)
agg <- do.call(rbind, lapply(split(s, list(s$table, s$test), drop = TRUE),
  function(x) data.frame(table = x$table[1], test = x$test[1],
    runs = nrow(x), capped = any(x$capped),
    p = x$p_sas[which(!is.na(x$p_sas))[1]],
    t_med = median(x$time_s), t_min = min(x$time_s),
    t_max = max(x$time_s))))
lr <- agg[agg$test == 'lrchi', ]
fi <- agg[agg$test == 'fisher', ]
x <- merge(lr, fi, by = 'table', suffixes = c('_lr', '_fi'))
x <- merge(x, pk[, c('table', 'm', 'k', 'n', 'p_g2', 'p_fisher', 'g2',
  'fisher', 'v5', 'fexact')], by = 'table')
stopifnot(nrow(x) == length(unique(s$table)))

rel <- function(a, b) abs(a - b) / b
ok_lr <- !x$capped_lr
cat('tables:', nrow(x), ' SAS G2 finished:', sum(ok_lr),
  ' SAS Fisher finished:', sum(!x$capped_fi), '\n')
cat('runs per test: G2', range(x$runs_lr), ' Fisher', range(x$runs_fi),
  '\n')
cat('p agreement, SAS G2 vs package: max relative difference',
  signif(max(rel(x$p_lr[ok_lr], x$p_g2[ok_lr])), 3), '\n')
cat('p agreement, SAS Fisher vs FEXACT: max relative difference',
  signif(max(rel(x$p_fi, x$p_fisher), na.rm = TRUE), 3), '\n')
cat('repeat spread (max / min time), median and max: G2',
  round(median(x$t_max_lr[ok_lr] / x$t_min_lr[ok_lr]), 2),
  round(max(x$t_max_lr[ok_lr] / x$t_min_lr[ok_lr]), 2), ' Fisher',
  round(median(x$t_max_fi / x$t_min_fi), 2),
  round(max(x$t_max_fi / x$t_min_fi), 2), '\n')
cat('SAS smallest time: G2', signif(min(x$t_min_lr), 3), 's  Fisher',
  signif(min(x$t_min_fi), 3), 's\n')

x$sas_lr_over_fi <- x$t_med_lr / x$t_med_fi
q <- function(v) round(quantile(v, c(0, 0.25, 0.5, 0.75, 1)), 2)
cat('\nSAS G2 time / SAS Fisher time (same server), quantiles:\n')
print(q(x$sas_lr_over_fi))
cat('package G2 time / package Fisher-mode time, same tables:\n')
print(q(x$g2 / x$fisher))

cat('\ntables where SAS G2 took over 0.1 s (times in s, package in ms):\n')
big <- x[x$t_med_lr > 0.1 | x$capped_lr, ]
big <- big[order(-big$t_med_lr), ]
print(data.frame(table = big$table, size = paste0(big$m, 'x', big$k),
  n = big$n, sas_g2 = signif(big$t_med_lr, 3), capped = big$capped_lr,
  sas_fisher = signif(big$t_med_fi, 3),
  ratio = signif(big$sas_lr_over_fi, 3),
  pkg_g2_ms = signif(big$g2 * 1e3, 3),
  fexact_ms = signif(big$fexact * 1e3, 3)), row.names = FALSE)
write.csv(x, file.path(d, 'sas_repeat_summary.csv'), row.names = FALSE)

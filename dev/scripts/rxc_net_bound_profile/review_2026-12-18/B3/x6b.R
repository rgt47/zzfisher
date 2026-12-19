o <- read.csv('<scratch>/review_B3/x6_orient.csv')
cat('non-square tables:', nrow(o), '\n')
for (s in unique(o$set)) { d <- o[o$set == s, ]; cat(sprintf('%s n=%d longer side as state / shorter: median %.2f, range %.2f to %.2f, share below 0.8: %.2f, above 1.25: %.2f\n', s, nrow(d), median(d$r), min(d$r), max(d$r), mean(d$r < 0.8), mean(d$r > 1.25))) }
g <- o[o$set == 'grid', ]
print(round(tapply(g$r, list(short_tied = g$short_tied, long_tied = g$long_tied), median), 2)); print(table(short_tied = g$short_tied, long_tied = g$long_tied))
print(round(tapply(g$r, paste(g$m, g$c, sep = 'x'), median), 2))
gl <- g[g$long_tied & !g$short_tied, ]; cat('long side tied, short side untied: n', nrow(gl), 'median', median(gl$r), 'range', range(gl$r), '\n')
gf <- g[!g$long_tied, ]; cat('long side untied: n', nrow(gf), 'median', median(gf$r), 'range', range(gf$r), 'best-of-two mean', mean(pmin(gf$r, 1)), '\n')
print(o[o$set != 'grid', c('table', 'm', 'c', 'work', 'work_s', 'r', 'short_tied', 'long_tied')], row.names = FALSE)

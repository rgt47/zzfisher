source('<scratch>/review_B3/tabs.R')
w <- function(r) sum(r$layers$nodes) + r$dfs + r$dfs_leafrows + sum(r$layers$carried) + r$cells
all <- c(cls, grid, wide)
set <- c(rep('mp', 6), rep('grid', length(grid)), rep('wide', length(wide)))
o <- list()
for (i in seq_along(all)) {
  x <- as_int(all[[i]]); if (nrow(x) == ncol(x)) next
  a <- b3_probe(x)
  tm <- system.time(b <- tryCatch(b3_probe(x, TRUE, TRUE, 0L, 0L, integer(0), TRUE), error = function(e) NULL))[['elapsed']]
  if (is.null(b)) next
  stopifnot(abs(a$p - b$p) / a$p < 1e-10)
  rs <- rowSums(x); cs <- colSums(x)
  if (nrow(x) > ncol(x)) { tmp <- rs; rs <- cs; cs <- tmp }   # rs: shorter side
  o[[length(o) + 1]] <- data.frame(set = set[i], table = names(all)[i], m = length(rs), c = length(cs),
    work = w(a), work_s = w(b), short_tied = any(duplicated(rs)), long_tied = any(duplicated(cs)))
}
o <- do.call(rbind, o); o$r <- o$work_s / o$work
write.csv(o, '<scratch>/review_B3/x6_orient.csv', row.names = FALSE)
cat('non-square tables:', nrow(o), '\n')
for (s in unique(o$set)) { d <- o[o$set == s, ]; cat(sprintf('%s n=%d longer side as state / shorter: median %.2f, range %.2f to %.2f, share below 0.8: %.2f\n', s, nrow(d), median(d$r), min(d$r), max(d$r), mean(d$r < 0.8))) }
g <- o[o$set == 'grid', ]
print(round(tapply(g$r, list(short_tied = g$short_tied, long_tied = g$long_tied), median), 2)); print(table(g$short_tied, g$long_tied))
print(round(tapply(g$r, paste(g$m, g$c, sep = 'x'), median), 2))
print(o[o$r < 0.8, c('table', 'm', 'c', 'work', 'work_s', 'short_tied', 'long_tied')], row.names = FALSE)

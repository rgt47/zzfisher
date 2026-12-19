## Accuracy of the local accumulation (t2r_lacc, t2r_all) where one
## last-column visit is the whole table: 2 x c and m x 2 tables, which
## the kernel orients to two columns, with totals up to several
## hundred. Reference: the unchanged kernel (compensated sum on every
## term), version 5, and a plain-sum copy for scale.
## usage: Rscript t2r_lacc_acc.R [name=file.cpp:export ...]
## Output: derived_data/rxc_tree_profile/t2r_lacc_acc[_<names>].csv
args <- commandArgs(TRUE)
source(file.path(dirname(normalizePath(sub('--file=', '', grep('--file=',
  commandArgs(FALSE), value = TRUE)))), 't2r_common.R'))
for (v in c('lacc', 'laccv', 'all', 'plain'))
  build(file.path(here, sprintf('t2r_%s.cpp', v)))
kern <- c(list(lacc = t2r_lacc, laccv = t2r_laccv, all = t2r_all,
  plain = t2r_plain),
  parse_vars(args))
e <- new.env(); e$here <- file.path(here, '..', 'rxc_net_bound_profile')
sys.source(file.path(e$here, 'v5x_tables.R'), envir = e)
set.seed(20261208)
rt <- function(m, c, n) repeat {
  pr <- outer(rgamma(m, 2), rgamma(c, 2))
  x <- matrix(as.integer(rmultinom(1, n, pr / sum(pr))), m, c)
  if (all(rowSums(x) > 0) && all(colSums(x) > 0)) return(x)
}
tabs <- e$wide
for (s in list(c(2, 6, 150), c(2, 8, 200), c(2, 10, 300), c(5, 2, 200),
  c(6, 2, 300), c(7, 2, 300), c(8, 2, 240), c(3, 2, 600), c(4, 2, 500),
  c(2, 5, 400), c(9, 2, 180), c(2, 12, 150)))
  for (r in 1:2) tabs[[sprintf('t_%dx%d_n%d_%d', s[1], s[2], s[3], r)]] <-
    rt(s[1], s[2], s[3])
res <- list()
for (nm in names(tabs)) {
  x <- as_int(tabs[[nm]])
  t1 <- system.time(pb <- k_base(x))[['elapsed']]
  d <- data.frame(table = nm, m = nrow(x), c = ncol(x), n = sum(x),
    secs = t1, p = pb, rel_v5 = abs(k_v5(x) - pb) / pb)
  for (k in names(kern)) d[[paste0('rel_', k)]] <- abs(kern[[k]](x) - pb) / pb
  res[[nm]] <- d
}
res <- do.call(rbind, res); rownames(res) <- NULL
write.csv(res, file.path(out, sprintf('t2r_lacc_acc%s.csv',
  if (length(args)) paste0('_', paste(names(parse_vars(args)), collapse = '_'))
  else '')), row.names = FALSE)
cols <- grep('^rel_', names(res), value = TRUE)
cat(nrow(res), 'tables; slowest base solve', max(res$secs), 's\n')
print(sapply(res[cols], function(v) c(max = max(v), median = median(v),
  over_1e12 = sum(v > 1e-12))))
print(res[order(-res$rel_lacc)[1:5], c('table', 'n', 'secs', 'p', cols)],
  digits = 3)

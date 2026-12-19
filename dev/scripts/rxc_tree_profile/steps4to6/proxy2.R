a <- read.csv('orient_data.csv'); dl <- readRDS('orient_tabs.rds')
lcomp <- function(tot, k) lchoose(tot + k - 1, k - 1)
feat <- function(d) {
  cs <- sort(colSums(d)); m <- nrow(d); cn <- length(cs)
  c(allcols = sum(lcomp(cs[-cn], m)),
    above = if (cn > 2) sum(lcomp(cs[seq_len(cn - 2)], m)) else 0,
    capped = { rs <- rowSums(d); # column vectors respecting row caps, approx by min(cap, c_j)
      sum(sapply(cs[-cn], function(cj) sum(log(pmin(rs, cj) + 1)))) },
    rows = m)
}
F <- t(sapply(a$tab, function(nm) feat(dl[[nm]]) - feat(t(dl[[nm]]))))
y <- log(a$flip_ms / a$keep_ms)   # >0 means keep is better
w <- pmax(a$keep_ms, a$flip_ms)
gm <- function(x) exp(mean(log(x)))
best <- pmin(a$keep_ms, a$flip_ms)
eval_rule <- function(keep) {
  chosen <- ifelse(keep, a$keep_ms, a$flip_ms)
  sel <- w > 0.1
  sprintf('regret gm %.3f  worst %.2f  wrong %d/%d  (heavy>10ms gm %.3f)',
    gm(chosen[sel] / best[sel]), max(chosen[sel] / best[sel]), sum(chosen[sel] > best[sel] * 1.05), sum(sel),
    gm(chosen[w > 10] / best[w > 10]))
}
for (k in colnames(F)) cat(sprintf('%-8s', k), eval_rule(F[, k] <= 0), '\n')
cat('always keep', eval_rule(rep(TRUE, nrow(a))), '\n')
cat('more rows  ', eval_rule(a$m >= a$c), '\n')
cat('fewer rows ', eval_rule(a$m <= a$c), '\n')
print(cbind(a[, c('tab', 'm', 'c', 'keep_ms', 'flip_ms')], round(F[, 1:3], 2))[order(y), ][1:65, ], row.names = FALSE)

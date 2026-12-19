## Final summary of the candidate from t2x_time_final_a.csv and
## t2x_time_final_b.csv (two runs): by size, in-sample sets (grid,
## sparse) and held-out sets (fresh, sparse2, big33) separately; and
## the dispatch rule tree_rule() of t2x_tables.R.
## usage: Rscript t2x_final.R
here <- dirname(normalizePath(sub('--file=', '', grep('--file=',
  commandArgs(FALSE), value = TRUE))))
out <- file.path(here, '..', '..', 'data', 'derived_data', 'rxc_tree_profile')
source(file.path(here, 't2x_tables.R'))
rd <- function(tag) read.csv(file.path(out, sprintf('t2x_time_%s.csv', tag)))
a <- rd('final_a'); b <- rd('final_b')
stopifnot(identical(a$table, b$table))
tabs <- c(grid = grid, sparse = sparse, fresh = fresh, sparse2 = sparse2,
  big33 = big33)
a$rule <- sapply(a$table, function(nm) tree_rule(tabs[[nm]]))
b$rule <- a$rule
gm <- function(v) exp(mean(log(v)))
md <- function(x) round(median(x), 2)
lev <- c('3x3', '3x4', '3x5', '4x4', '4x5', '4x6', '5x5')
summ <- function(d, lab) {
  d$sz <- factor(d$size, lev)
  d$held <- ifelse(d$set %in% c('grid', 'sparse'), 'in-sample', 'held-out')
  cat(sprintf('\n== run %s: candidate by size\n', lab))
  f <- function(g) c(n = nrow(g), cand_base = md(g$cand / g$base),
    worst = round(max(g$cand / g$base), 2),
    base_fx = md(g$base / g$fexact), cand_fx = md(g$cand / g$fexact),
    cand_v5 = md(g$cand / g$v5), gm_v5 = round(gm(g$cand / g$v5), 2),
    beats_fx = sum(g$cand < g$fexact), beats_v5 = sum(g$cand < g$v5),
    fastest = sum(g$cand < pmin(g$fexact, g$v5)),
    base_fastest = sum(g$base < pmin(g$fexact, g$v5)))
  print(t(sapply(split(d, list(d$held, d$sz), drop = TRUE), f)))
  cat('big33 only:\n'); print(f(d[d$set == 'big33', ]))
  cat(sprintf('\n== run %s: dispatch rule (tree where tree_rule, else version 5)\n', lab))
  d$disp <- ifelse(d$rule, d$cand, d$v5)
  g <- function(x) c(n = nrow(x), rule_tables = sum(x$rule),
    tree_wins_in_rule = sum(x$cand[x$rule] < x$v5[x$rule]),
    cand_v5_in_rule = md(x$cand[x$rule] / x$v5[x$rule]),
    worst_in_rule = round(max(x$cand[x$rule] / x$v5[x$rule]), 2),
    tree_wins_outside = sum(x$cand[!x$rule] < x$v5[!x$rule]),
    total_disp_over_v5 = round(sum(x$disp) / sum(x$v5), 3),
    gm_disp_over_v5 = round(gm(x$disp / x$v5), 3),
    disp_beats_fx = sum(x$disp < x$fexact), v5_beats_fx = sum(x$v5 < x$fexact))
  print(t(sapply(split(d, d$held), g)))
  sm <- d[d$size %in% c('3x3', '3x4', '3x5', '4x4'), ]
  cat('small sizes only:\n'); print(t(sapply(split(sm, sm$held), g)))
}
summ(a, 'a'); summ(b, 'b')
cat('\n== repeatability: cand / base per table, run a against run b\n')
ra <- a$cand / a$base; rb <- b$cand / b$base
print(round(c(cor = cor(log(ra), log(rb)),
  med_abs_log_diff = median(abs(log(ra) - log(rb)))), 3))

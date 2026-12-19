## Table sets of the tree speedup study (sourced by the t2x_* scripts).
## 'here' must be the folder of this file.
##   grid    the random grid of rxc_net_bound_profile/v5x_tables.R
##           (seeds 20261124 and 20261126; 'tied' and 'free' families)
##   held    the same grid for seed 20261201 (network study's hold-out)
##   fresh   the same grid for seed 20261203, unused before this study
##   sparse  sets 'grid' and 'ugrid' of benchmark_rxc_tree_dp_fexact.R
##           (row totals 2 to 10), regenerated from the same seeds
##   fixed   the fixed set of tables.R (mp1 to mp5 and eight random)
##   check   correctness set: the network study's check set plus 2 x c,
##           m x 2, transposed and empty-line tables
##   smallp  diag(k, 3), k = 8, 16, 20
## Sizes: 'small' is 3 x 3, 3 x 4, 3 x 5 and 4 x 4 (either orientation),
## 'mid' is 4 x 5, 4 x 6 and 5 x 5; larger tables are not timed.
local({
  h <- here
  e <- new.env()
  e$here <- file.path(h, '..', 'rxc_net_bound_profile')
  sys.source(file.path(e$here, 'v5x_tables.R'), envir = e)
  f <- new.env()
  sys.source(file.path(h, 'tables.R'), envir = f)
  ## assign(), not <<-: 'grid' is also a locked binding in graphics
  g <- globalenv()
  for (v in c('grid', 'held', 'grid_of', 'smallp', 'as_int'))
    assign(v, e[[v]], envir = g)
  assign('net_check', e$check, envir = g)
  assign('fixed', c(f$mp, f$rnd), envir = g)
})
fresh <- grid_of(20261203L)
rand_rho <- function(m, c, rho) {
  y <- matrix(0L, m, c)
  for (i in 1:m) {
    draw <- sample.int(c, rho[(i - 1) %% length(rho) + 1], replace = TRUE)
    for (j in 1:c) y[i, j] <- sum(draw == j)
  }
  y
}
sparse <- local({
  set.seed(20260411)
  cells <- expand.grid(m = 3:5, c = 3:4, rho = c(2, 4, 6, 8))
  out <- list()
  for (k in seq_len(nrow(cells))) for (rep in 1:6) {
    dat <- rand_rho(cells$m[k], cells$c[k], cells$rho[k])
    if (any(colSums(dat) == 0) || any(rowSums(dat) == 0)) next
    out[[sprintf('sg_m%d_c%d_rho%d_%d', cells$m[k], cells$c[k],
      cells$rho[k], rep)]] <- dat
  }
  set.seed(20261119)
  ucells <- expand.grid(m = 3:5, c = 3:4)
  for (k in seq_len(nrow(ucells))) for (rep in 1:6) {
    mm <- ucells$m[k]; cc <- ucells$c[k]
    dat <- rand_rho(mm, cc, sample(2:10, mm, replace = TRUE))
    if (any(colSums(dat) == 0)) next
    out[[sprintf('su_m%d_c%d_%d', mm, cc, rep)]] <- dat
  }
  out
})
size_of <- function(x) sprintf('%dx%d', min(dim(x)), max(dim(x)))
size_class <- function(x) {
  s <- size_of(x)
  if (s %in% c('3x3', '3x4', '3x5', '4x4')) 'small' else
    if (s %in% c('4x5', '4x6', '5x5')) 'mid' else 'large'
}
keep <- function(tabs, cls) tabs[sapply(tabs, size_class) %in% cls]
check <- local({
  set.seed(20261204L)
  extra <- list(
    c_2x3 = matrix(c(3L, 1L, 2L, 0L, 4L, 2L), 2),
    c_2x6 = matrix(c(2L, 1L, 0L, 3L, 1L, 2L, 0L, 1L, 4L, 2L, 1L, 0L), 2),
    c_5x2 = matrix(c(2L, 1L, 0L, 3L, 1L, 2L, 0L, 1L, 4L, 2L), 5),
    c_6x2 = matrix(c(1L, 0L, 2L, 3L, 0L, 1L, 2L, 2L, 0L, 1L, 3L, 1L), 6),
    c_tall = t(matrix(c(5L, 1L, 0L, 2L, 0L, 3L, 1L, 4L, 2L, 0L, 1L, 6L,
      0L, 2L, 1L), 3)),
    c_zcol = cbind(c(2L, 1L, 3L), 0L, c(0L, 4L, 1L), c(1L, 1L, 2L)),
    c_big3 = matrix(c(30L, 5L, 2L, 4L, 25L, 6L, 3L, 7L, 28L), 3))
  for (k in 1:12) extra[[sprintf('c_r%d', k)]] <-
    r2dtable(1, as.integer(rmultinom(1, 30, rep(1, 3 + k %% 3))),
      as.integer(rmultinom(1, 30, rep(1, 3 + k %% 2))))[[1]]
  c(keep(net_check, c('small', 'mid')),
    net_check[grep('^e_|^mp_mp[12]$', names(net_check))], extra)
})
check <- check[!duplicated(names(check))]
## Held-out sets for the final evaluation (seeds unused before):
##   sparse2  the generators of 'sparse' with seeds 20261205/20261207
##   big33    3 x 3 tables with totals 60, 100 and 150 (seed 20261206)
sparse2 <- local({
  set.seed(20261205)
  cells <- expand.grid(m = 3:5, c = 3:4, rho = c(2, 4, 6, 8))
  out <- list()
  for (k in seq_len(nrow(cells))) for (rep in 1:6) {
    dat <- rand_rho(cells$m[k], cells$c[k], cells$rho[k])
    if (any(colSums(dat) == 0) || any(rowSums(dat) == 0)) next
    out[[sprintf('sg2_m%d_c%d_rho%d_%d', cells$m[k], cells$c[k],
      cells$rho[k], rep)]] <- dat
  }
  set.seed(20261207)
  ucells <- expand.grid(m = 3:5, c = 3:4)
  for (k in seq_len(nrow(ucells))) for (rep in 1:6) {
    mm <- ucells$m[k]; cc <- ucells$c[k]
    dat <- rand_rho(mm, cc, sample(2:10, mm, replace = TRUE))
    if (any(colSums(dat) == 0)) next
    out[[sprintf('su2_m%d_c%d_%d', mm, cc, rep)]] <- dat
  }
  out
})
big33 <- local({
  set.seed(20261206)
  out <- list()
  for (n in c(60, 100, 150)) for (rep in 1:5) repeat {
    pr <- outer(rgamma(3, 2), rgamma(3, 2))
    x <- matrix(as.integer(rmultinom(1, n, pr / sum(pr))), 3, 3)
    if (all(rowSums(x) > 0) && all(colSums(x) > 0)) {
      out[[sprintf('b33_n%d_%d', n, rep)]] <- x; break
    }
  }
  out
})
## Dispatch rule of the study, fixed on 2026-11-24 from the grid and
## sparse sets before any held-out table was timed: prefer the tree
## when the table has a side of 3 and either the other side is 3 or
## the total is at most 12.
tree_rule <- function(x) min(dim(x)) == 3 &&
  (max(dim(x)) == 3 || sum(x) <= 12)

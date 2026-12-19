## Table sets of the speedup study (sourced by the v5x_* scripts).
##   prof    the 51 profiling tables of tables.R
##   grid    paper 06's grid for seeds 20261124 and 20261126 (the tables
##           of v5_grid.R)
##   held    the same grid for seed 20261201, reserved for the final
##           evaluation of a chosen variant
##   check   the correctness set of v5_check.R (tied and edge tables)
##   smallp  diag(k, 3), k = 8, 16, 20
##   wide    twelve 2 x c and 3 x c tables, c from 8 to 15 (seed 20261202)
## 'here' must be the folder of this file.
local({
  e <- new.env()
  sys.source(file.path(here, 'tables.R'), envir = e)
  prof <<- e$tabs
})
rand_tied <- function(m, c, rho) {
  y <- matrix(0L, m, c)
  for (i in 1:m) {
    draw <- sample.int(c, rho, replace = TRUE)
    for (j in 1:c) y[i, j] <- sum(draw == j)
  }
  y
}
rand_free <- function(m, c, n) {
  pr <- outer(rgamma(m, 2), rgamma(c, 2))
  matrix(as.integer(rmultinom(1, n, pr / sum(pr))), m, c)
}
grid_specs <- list(
  list('tied', 3, 3, 6), list('tied', 4, 3, 5), list('tied', 3, 3, 12),
  list('tied', 4, 3, 9), list('tied', 5, 3, 7), list('tied', 6, 3, 5),
  list('tied', 3, 4, 10), list('tied', 4, 4, 6), list('tied', 6, 4, 5),
  list('tied', 5, 5, 4), list('tied', 5, 5, 7), list('tied', 6, 5, 5),
  list('tied', 7, 5, 5), list('tied', 6, 6, 5),
  list('free', 3, 3, 40), list('free', 4, 3, 36), list('free', 5, 3, 35),
  list('free', 3, 4, 40), list('free', 4, 4, 30), list('free', 6, 4, 30),
  list('free', 5, 5, 30), list('free', 6, 5, 30), list('free', 6, 6, 28))
grid_of <- function(seed) {
  set.seed(seed)
  tabs <- list()
  for (s in grid_specs) for (r in 1:5) {
    dat <- if (s[[1]] == 'tied') rand_tied(s[[2]], s[[3]], s[[4]]) else
      rand_free(s[[2]], s[[3]], s[[4]])
    if (any(colSums(dat) == 0L) || any(rowSums(dat) == 0L)) next
    tabs[[sprintf('g%d_%s_%d', seed, paste(unlist(s), collapse = '_'),
      r)]] <- dat
  }
  tabs
}
grid <- c(grid_of(20261124L), grid_of(20261126L))
held <- grid_of(20261201L)
local({
  set.seed(20261124)
  tied <- list()
  for (s in list(c(3, 3, 6), c(4, 3, 5), c(4, 4, 6), c(5, 5, 4),
    c(6, 5, 5), c(6, 6, 5), c(7, 5, 5), c(3, 6, 8))) for (k in 1:4)
    tied[[sprintf('tied_%dx%d_%d', s[1], s[2], k)]] <-
      rand_tied(s[1], s[2], s[3])
  edge <- list(e_diag = diag(5L, 3), e_id4 = diag(1L, 4),
    e_const = matrix(2L, 4, 4),
    e_zero = matrix(c(3L, 0L, 2L, 0L, 0L, 0L, 1L, 0L, 4L), 3),
    e_wide = matrix(c(2L, 1L, 0L, 3L, 1L, 2L, 0L, 1L, 4L, 2L, 1L, 0L,
      1L, 2L), 2),
    e_zrow = rbind(c(1L, 2L, 3L), 0L, c(2L, 0L, 1L)),
    e_2x2 = matrix(c(3L, 1L, 1L, 3L), 2))
  check <<- c(prof, tied, edge)
})
## wide tables with two or three rows (the shape of mp1 and mp4), which
## the grid does not contain
wide <- local({
  set.seed(20261202L)
  w <- list()
  for (s in list(c(2, 8, 40), c(2, 12, 50), c(2, 15, 60), c(3, 8, 30),
    c(3, 10, 30), c(3, 12, 36))) for (r in 1:2) repeat {
    x <- rand_free(s[1], s[2], s[3])
    if (all(colSums(x) > 0) && all(rowSums(x) > 0)) {
      w[[sprintf('wide_%dx%d_%d', s[1], s[2], r)]] <- x; break
    }
  }
  w
})
smallp <- list(sp_diag8 = diag(8L, 3), sp_diag16 = diag(16L, 3),
  sp_diag20 = diag(20L, 3))
as_int <- function(x) { storage.mode(x) <- 'integer'; x }

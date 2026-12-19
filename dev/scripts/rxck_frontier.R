# rxck_frontier.R
#
# Frontier study for the m x c x k no-three-way-interaction routine
# (.rxck_tree_memo_cpp), for analysis/report/03-rxcxk/report.Rmd.
# For each shape, Poisson mean and seed, draw one array, then record
# n, the fiber size and the elapsed time of one kernel call. Run on
# an idle machine; timings under load are not meaningful.
#
# Usage, from the repository root:
#   Rscript analysis/scripts/rxck_frontier.R
# Set RXCK_FRONTIER_SMOKE=1 for a tiny grid that only checks that
# the script runs (its output is written to a temporary file).
# Set RXCK_FRONTIER_DRY=1 to report, without enumerating, how many
# grid cells exceed the skip bounds below.

suppressMessages(pkgload::load_all('.', quiet = TRUE))

smoke <- nzchar(Sys.getenv('RXCK_FRONTIER_SMOKE'))

# Fiber size by an R enumerator over the free block, with the same
# completion and margin checks as the knit-time enumerator. Stops
# early (returns NA) when the count exceeds `cap`.
fiber_count <- function(arr, cap = 2e5) {
  d <- dim(arr); m <- d[1]; cc <- d[2]; kk <- d[3]
  ab <- apply(arr, c(1, 2), sum)
  ac <- apply(arr, c(1, 3), sum)
  bc <- apply(arr, c(2, 3), sum)
  y <- array(0L, d)
  n <- 0
  free <- as.matrix(expand.grid(i = 1:(m - 1), j = 1:(cc - 1),
                                s = 1:(kk - 1)))
  nf <- nrow(free)
  rec <- function(t) {
    if (n > cap) return(invisible(NULL))
    if (t > nf) {
      z <- y
      for (s in 1:(kk - 1)) {
        for (i in 1:(m - 1))
          z[i, cc, s] <- ac[i, s] - sum(z[i, 1:(cc - 1), s])
        for (j in 1:cc)
          z[m, j, s] <- bc[j, s] - sum(z[1:(m - 1), j, s])
      }
      for (i in 1:m) for (j in 1:cc)
        z[i, j, kk] <- ab[i, j] - sum(z[i, j, 1:(kk - 1)])
      if (any(z < 0)) return(invisible(NULL))
      if (all(apply(z, c(1, 2), sum) == ab) &&
          all(apply(z, c(1, 3), sum) == ac) &&
          all(apply(z, c(2, 3), sum) == bc)) n <<- n + 1
      return(invisible(NULL))
    }
    i <- free[t, 1]; j <- free[t, 2]; s <- free[t, 3]
    for (x in 0:min(ab[i, j], ac[i, s], bc[j, s])) {
      y[i, j, s] <<- x
      rec(t + 1)
    }
    y[i, j, s] <<- 0L
    invisible(NULL)
  }
  rec(1L)
  if (n > cap) NA_real_ else n
}

if (smoke) {
  shapes <- list(c(2, 2, 2), c(2, 2, 3))
  lambdas <- c(1, 2)
  seeds <- 1:2
} else {
  shapes <- list(c(2, 2, 3), c(2, 2, 4), c(2, 2, 5), c(2, 2, 6),
                 c(2, 2, 8), c(3, 3, 2), c(2, 3, 3), c(3, 3, 3),
                 c(4, 3, 2))
  lambdas <- c(1, 2, 4, 6)
  seeds <- 1:5
}

# Upper bound on the number of free-block assignments: the product
# over free cells of (min of the three margins + 1). Neither the R
# counter nor the kernel can be interrupted, so cells above these
# bounds are skipped and recorded as NA.
leaf_bound <- function(arr) {
  d <- dim(arr)
  ab <- apply(arr, c(1, 2), sum)
  ac <- apply(arr, c(1, 3), sum)
  bc <- apply(arr, c(2, 3), sum)
  free <- expand.grid(i = 1:(d[1] - 1), j = 1:(d[2] - 1),
                      s = 1:(d[3] - 1))
  prod(purrr::pmap_dbl(free, \(i, j, s)
    min(ab[i, j], ac[i, s], bc[j, s]) + 1))
}
max_bound_count <- 1e6
max_bound_kernel <- 1e10
dry_run <- nzchar(Sys.getenv('RXCK_FRONTIER_DRY'))

grid <- expand.grid(shape = seq_along(shapes), lambda = lambdas,
                    seed = seeds)
rows <- purrr::pmap(grid, function(shape, lambda, seed) {
  d <- shapes[[shape]]
  set.seed(seed)
  arr <- array(as.integer(rpois(prod(d), lambda)), dim = d)
  b <- leaf_bound(arr)
  p <- NA_real_; el <- NA_real_; fib <- NA_real_
  if (!dry_run && b <= max_bound_kernel)
    el <- system.time(p <- .rxck_tree_memo_cpp(arr))[['elapsed']]
  if (!dry_run && b <= max_bound_count) fib <- fiber_count(arr)
  data.frame(shape = paste(d, collapse = ' x '), lambda = lambda,
             seed = seed, n = sum(arr), leaf_bound = b, fiber = fib,
             p = p, elapsed_s = el)
})
res <- do.call(rbind, rows)
stopifnot(nrow(res) == nrow(grid),
          all(is.na(res$p) | (res$p >= 0 & res$p <= 1)))
if (dry_run) {
  message('cells: ', nrow(res),
          '; above count bound: ', sum(res$leaf_bound > max_bound_count),
          '; above kernel bound: ',
          sum(res$leaf_bound > max_bound_kernel))
  quit(save = 'no')
}

out <- if (smoke) tempfile(fileext = '.csv') else
  'analysis/data/derived_data/rxck_frontier.csv'
write.csv(res, out, row.names = FALSE)
sys_line <- function(cmd) {
  tryCatch(paste(system(cmd, intern = TRUE), collapse = ' '),
           error = function(e) NA_character_,
           warning = function(w) NA_character_)
}
if (!smoke) {
  writeLines(c(capture.output(sessionInfo()),
               paste('cpu:', sys_line('sysctl -n machdep.cpu.brand_string')),
               paste('load:', sys_line('sysctl -n vm.loadavg'))),
             'analysis/data/derived_data/rxck_frontier_session.txt')
}
message('wrote ', out, ' (', nrow(res), ' rows)')

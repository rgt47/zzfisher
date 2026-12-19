# check_convex_region_general.R
#
# Brute-force checks of the convex-region result beyond two-way
# independence (paper 07, Section 4; papers 02 and 05 prove the
# two-way case). For a log-linear model with sufficient margins fixed,
# the conditional probability is proportional to prod 1/y_i!, so for
# any threshold the tables MORE probable than it ("U") are the fiber's
# points inside a convex set. The same holds for any cell-separable
# convex statistic whose fitted values depend only on the margins
# (Pearson X^2, likelihood ratio G^2): U = {statistic < observed}.
#
# Checked on enumerated fibers of four models and three statistics:
#   seg_viol    lattice points on segments between two U tables that
#               are not in U (the theorem says 0)
#   s_witness   pairs of S tables (the tail) with a lattice point of U
#               between them (S is not convex when > 0)
#   For the cell-by-cell tree (cells in array order, prefix = node):
#   gap_nodes   nodes whose next-cell feasible values are not an
#               integer interval (holes in the fiber's projection)
#   uint_fail   nodes where the next-cell values having some
#               completion in U are not an integer interval
#   conc_fail   nodes where the best completion log-probability is
#               not concave in the next-cell value (over an interval)
#
#   Rscript analysis/scripts/check_convex_region_general.R
#
# Output: analysis/data/derived_data/convex_region_general.csv

set.seed(20261124)
tol <- 3.45254e-7

# Enumerate the fiber of array y0 under the margins in `gens` (a list
# of integer vectors of dimension indices). Cells are visited in array
# order; each cell is bounded by the residuals of every margin it
# feeds, and a table is kept when every residual is zero.
enum_fiber <- function(y0, gens) {
  d <- dim(y0)
  N <- length(y0)
  idx <- arrayInd(seq_len(N), d)
  marg <- lapply(gens, function(g) {
    key <- apply(idx[, g, drop = FALSE], 1, paste, collapse = ',')
    f <- factor(key)
    list(id = as.integer(f), res = as.numeric(tapply(as.vector(y0), f, sum)))
  })
  # Last cell of each margin group: the residual must close to zero.
  last <- lapply(marg, function(m) {
    v <- integer(max(m$id))
    v[m$id] <- seq_len(N)
    v
  })
  out <- list()
  cur <- integer(N)
  res <- lapply(marg, `[[`, 'res')
  rec <- function(t) {
    if (t > N) {
      out[[length(out) + 1L]] <<- cur
      return(invisible())
    }
    hi <- min(vapply(seq_along(marg), function(g) {
      res[[g]][marg[[g]]$id[t]]
    }, 0))
    lo <- 0
    for (g in seq_along(marg)) {
      grp <- marg[[g]]$id[t]
      if (last[[g]][grp] == t) lo <- max(lo, res[[g]][grp])
    }
    if (lo > hi) return(invisible())
    for (x in lo:hi) {
      ok <- TRUE
      for (g in seq_along(marg)) {
        grp <- marg[[g]]$id[t]
        if (last[[g]][grp] == t && res[[g]][grp] != x) ok <- FALSE
      }
      if (!ok) next
      cur[t] <<- x
      for (g in seq_along(marg)) {
        grp <- marg[[g]]$id[t]
        res[[g]][grp] <<- res[[g]][grp] - x
      }
      rec(t + 1L)
      for (g in seq_along(marg)) {
        grp <- marg[[g]]$id[t]
        res[[g]][grp] <<- res[[g]][grp] + x
      }
    }
    cur[t] <<- 0L
    invisible()
  }
  rec(1L)
  do.call(rbind, out)
}

# Statistics on the fiber (rows = tables). Larger value = more extreme
# for all three, so U = {stat < stat_obs} up to a tie tolerance.
stats_of <- function(Fb, y0, gens) {
  e <- as.vector(loglin(y0 + 0, gens, fit = TRUE, print = FALSE)$fit)
  lp <- -rowSums(lfactorial(Fb))
  x2 <- rowSums(sweep(sweep(Fb, 2, e), 2, sqrt(e), '/')^2)
  ylogy <- ifelse(Fb > 0, Fb * log(Fb), 0)
  g2 <- 2 * rowSums(ylogy - sweep(Fb, 2, log(e), '*'))
  list(prob = -lp, X2 = x2, G2 = g2)
}

check_one <- function(model, y0, gens, max_pairs = 3000) {
  Fb <- enum_fiber(y0, gens)
  nf <- nrow(Fb)
  key <- apply(Fb, 1, paste, collapse = ',')
  obs <- which(key == paste(as.vector(y0), collapse = ','))
  stopifnot(length(obs) == 1)
  st <- stats_of(Fb, y0, gens)
  rows <- list()
  for (sname in names(st)) {
    s <- st[[sname]]
    rel <- if (sname == 'prob') log1p(tol) else 1e-9 * max(1, abs(s[obs]))
    inU <- s < s[obs] - rel
    U <- which(inU)
    S <- which(!inU)
    seg_check <- function(a_set, b_set, want_in_U) {
      if (length(a_set) < 2) return(c(0, 0))
      pairs <- if (length(a_set) * (length(a_set) - 1) / 2 <= max_pairs) {
        t(combn(a_set, 2))
      } else {
        cbind(sample(a_set, max_pairs, TRUE), sample(a_set, max_pairs, TRUE))
      }
      hits <- 0
      tested <- 0
      for (k in seq_len(nrow(pairs))) {
        a <- Fb[pairs[k, 1], ]
        b <- Fb[pairs[k, 2], ]
        dlt <- b - a
        g <- Reduce(function(u, v) {
          while (v) { r <- u %% v; u <- v; v <- r }
          u
        }, abs(dlt[dlt != 0]), 0)
        if (g < 2) next
        for (j in 1:(g - 1)) {
          z <- paste(a + j * dlt / g, collapse = ',')
          w <- match(z, key)
          tested <- tested + 1
          if (want_in_U && !inU[w]) hits <- hits + 1
          if (!want_in_U && inU[w]) hits <- hits + 1
        }
      }
      c(hits, tested)
    }
    sv <- seg_check(U, U, TRUE)
    sw <- seg_check(S, S, FALSE)
    # Node checks of the cell-by-cell tree.
    gap <- 0; ufail <- 0; cfail <- 0; nodes <- 0
    N <- ncol(Fb)
    for (t in seq_len(N - 1)) {
      pre <- if (t == 1) rep('', nf) else
        apply(Fb[, 1:(t - 1), drop = FALSE], 1, paste, collapse = ',')
      for (grp in split(seq_len(nf), pre)) {
        xs <- Fb[grp, t]
        xv <- sort(unique(xs))
        if (length(xv) < 2) next
        nodes <- nodes + 1
        if (max(xv) - min(xv) + 1 != length(xv)) gap <- gap + 1
        xu <- sort(unique(xs[inU[grp]]))
        if (length(xu) > 1 && max(xu) - min(xu) + 1 != length(xu)) {
          ufail <- ufail + 1
        }
        if (sname == 'prob' && max(xv) - min(xv) + 1 == length(xv) &&
            length(xv) >= 3) {
          best <- vapply(xv, function(v) min(s[grp][xs == v]), 0)
          d2 <- diff(diff(-best))
          if (any(d2 > 1e-9)) cfail <- cfail + 1
        }
      }
    }
    rows[[sname]] <- data.frame(
      model = model, dims = paste(dim(y0), collapse = 'x'), n = sum(y0),
      fiber = nf, stat = sname, n_U = length(U), seg_tested = sv[2],
      seg_viol = sv[1], s_tested = sw[2], s_witness = sw[1],
      nodes = nodes, gap_nodes = gap, uint_fail = ufail,
      conc_fail = if (sname == 'prob') cfail else NA)
  }
  do.call(rbind, rows)
}

models <- list(
  indep2 = list(dims = list(c(3, 3), c(3, 4), c(4, 4)),
                gens = list(1, 2), lam = 1.2),
  nti = list(dims = list(c(2, 2, 3), c(2, 2, 4), c(2, 3, 3),
                         c(3, 3, 2), c(3, 3, 3)),
             gens = list(c(1, 2), c(1, 3), c(2, 3)), lam = 1.5),
  condind = list(dims = list(c(2, 3, 2), c(3, 3, 2)),
                 gens = list(c(1, 3), c(2, 3)), lam = 1),
  mutual = list(dims = list(c(2, 2, 2)),
                gens = list(1, 2, 3), lam = 0.9))

res <- list()
for (mname in names(models)) {
  M <- models[[mname]]
  for (d in M$dims) {
    done <- 0
    tries <- 0
    while (done < 4 && tries < 60) {
      tries <- tries + 1
      y0 <- array(rpois(prod(d), M$lam), dim = d)
      if (sum(y0) < 4) next
      sz <- tryCatch(nrow(enum_fiber(y0, M$gens)), error = function(e) 0)
      if (is.null(sz) || sz < 15 || sz > 4000) next
      res[[length(res) + 1L]] <- check_one(mname, y0, M$gens)
      done <- done + 1
      cat(sprintf('%-7s %-6s n %3d fiber %5d\n', mname,
                  paste(d, collapse = 'x'), sum(y0), sz))
    }
  }
}
out <- do.call(rbind, res)
write.csv(out, 'analysis/data/derived_data/convex_region_general.csv',
          row.names = FALSE)
agg <- aggregate(cbind(fiber, seg_tested, seg_viol, s_witness, nodes,
                       gap_nodes, uint_fail, conc_fail) ~ model + stat,
                 out, sum, na.action = na.pass)
print(agg)

# rxc_tree_twocol.R
#
# Pure R version of src/rxc_tree_twocol.cpp, the second-generation tree
# kernel for Fisher's exact test in m x c tables (code label
# tree-rxc-dp). It follows the C++ file function for function, so
# that the algorithm can be read and run without a compiler. It is a
# reference implementation, not a fast one.
#
# ---- The problem -------------------------------------------------------
#
# Given a table with fixed row and column totals, the p-value is the
# total probability of all tables with those totals that are no more
# probable than the observed one. The probability of a table is
#
#     Pr(table) = K * prod over cells of 1 / cell!,
#     K = prod(row totals!) prod(column totals!) / n!.
#
# Everything is done with logs. A table is in the significance region
# S when its log-probability is at most `log_thresh`, the
# log-probability of the observed table plus a small tie tolerance.
# The other tables form the region U.
#
# ---- The algorithm -----------------------------------------------------
#
# A table with given totals is fixed by its (m - 1)(c - 1) free cells:
# every cell outside the last row and the last column. The free cells
# are filled one at a time, down each column and then on to the next
# column. That is a tree: a node is a partial table, and its children
# are the values the next free cell can take. Partial tables are never
# merged, which is what makes this a tree and not a network algorithm.
#
#   prefix mass   The total probability of all tables below a node. It
#                 has a closed form, a product of one hypergeometric
#                 term per filled cell (Pagano and Halvorsen 1981). It
#                 is also an upper bound on the probability of each
#                 table below the node.
#   skip          If an upper bound on the log-probability of every
#                 table below a child is at most log_thresh, all of
#                 them are in S. The child's prefix mass is added to
#                 the p-value and the child is not entered.
#   bounds        Three upper bounds are tried, cheapest first: the
#                 prefix mass itself, water-filling (the rest of the
#                 current column spread as evenly as the row residuals
#                 allow, later columns spread evenly), and U2 (the
#                 later columns merged into one; see traverse()).
#   cutoff        A child's bound is concave in the value placed, so
#                 the children that are not skipped form an interval.
#                 After that interval, the first skipped child means
#                 every later child is skipped too.
#   last column   When only the last free column is left, what remains
#                 is an m x 2 table on the residual row totals. There
#                 the largest and the smallest log-probability below
#                 every node can be computed exactly, so a search with
#                 those exact bounds finishes the column
#                 (last_column()).
#
# No lower bound is used above the last free column: a subtree wholly
# in U is found when its last-column problems are.
#
# ---- Conventions in this file ------------------------------------------
#
#   * Rows are i = 1..m, columns j = 1..n_cols, path positions
#     t = 1..t_max, in column order.
#   * Vectors indexed by a count v (lf) hold the value for v at
#     position v + 1, because R vectors start at 1.
#   * Matrices indexed by (row k, units b) use position [k, b + 1].
#   * Suffix-sum vectors have one entry more than the vector they sum;
#     entry i is the sum over positions i and later, and the last
#     entry is the empty sum, 0.
#   * The working state (residual totals, the p-value, the current
#     last-column problem) lives in the body of .rxc_tree_twocol(); the
#     helper functions are closures that update it with `<<-`.
#
# ---- Differences from the C++ file -------------------------------------
#
# None of these changes a p-value beyond rounding.
#
#   * Log factorials come from lgamma().
#   * The last-column tables are cached under a character key in an
#     environment, so there is no limit of 64 bits on the key and the
#     cache is always used.
#   * The masses a node adds in closed form are summed with sum()
#     over a vector where the C++ file adds them one at a time.
#   * R checks for a user interrupt itself.
#   * The input is validated here, and a matrix of doubles is
#     accepted if its entries are whole numbers.

#' Fisher's exact test for an m x c table: tree kernel in pure R
#'
#' Computes the p-value of Fisher's exact test of independence in an
#' m x c contingency table by a depth-first search over the free
#' cells with bounds, as implemented in `src/rxc_tree_twocol.cpp`. The
#' result matches `stats::fisher.test()` to about 1e-13. The routine
#' is intended for small tables (up to about 4 x 4); its work grows
#' quickly beyond that.
#'
#' @param dat A numeric matrix of non-negative whole numbers, without
#'   missing values, with at least two rows and two columns.
#' @param stats If `TRUE`, also return work counters.
#'
#' @return If `stats` is `FALSE`, the p-value. If `TRUE`, a list with
#'   elements `p` and `counts`, a named vector: `nodes` (nodes above
#'   the last free column), `children` (children tested there),
#'   `descents` (children entered), `lastcol` (last-column problems)
#'   and `tables` (last-column bound tables built).
#'
#' @examples
#' x <- matrix(c(2, 0, 1, 1, 3, 1, 1, 0, 3), nrow = 3)
#' .rxc_tree_twocol(x)
#' stats::fisher.test(x)$p.value
#'
#' @keywords internal
#' @noRd
.rxc_tree_twocol <- function(dat, stats = FALSE) {
  # Relative tolerance within which a table counts as equally
  # probable as the observed one; the value used by fisher.test().
  tie_tol <- 3.45254e-7

  # ---- Input -----------------------------------------------------------

  stopifnot(
    'dat must be a numeric matrix' = is.matrix(dat) && is.numeric(dat),
    'dat must have at least 2 rows' = nrow(dat) >= 2,
    'dat must have at least 2 columns' = ncol(dat) >= 2,
    'dat must not contain NA' = !anyNA(dat),
    'dat entries must be non-negative' = all(dat >= 0),
    'dat entries must be whole numbers' = all(dat == round(dat)),
    'table total too large' = sum(dat) <= .Machine$integer.max - 2
  )
  dat <- unname(dat)

  # ---- Fixed orientation and order -------------------------------------
  #
  # The p-value does not change when rows or columns are permuted or
  # the table is transposed, but the size of the tree does. Columns
  # go in ascending order of total, so the largest column is the one
  # determined by the others and the second largest is the last free
  # column, which is solved exactly. Rows go in descending order, so
  # the determined last row is the smallest. The orientation is the
  # one with fewer ways to fill the columns above the last free one:
  # the sum, over every column but the two largest, of
  # log choose(total + m - 1, m - 1). Ties keep the table as given.

  orient_cost <- function(totals, m) {
    small <- utils::head(sort(totals), -2)
    sum(lchoose(small + m - 1, m - 1))
  }

  if (orient_cost(rowSums(dat), ncol(dat)) <
        orient_cost(colSums(dat), nrow(dat))) {
    dat <- t(dat)
  }
  # order() leaves ties in their given order
  dat <- dat[order(-rowSums(dat)), order(colSums(dat)), drop = FALSE]

  m <- nrow(dat)
  n_cols <- ncol(dat)
  row_tot <- rowSums(dat)
  col_tot <- colSums(dat)
  n <- sum(dat)

  # ---- Tables and constants --------------------------------------------

  lf <- lgamma(0:(n + 1) + 1)  # log(v!) at position v + 1

  # log K; the log-probability of a table is log_k - sum(log(cell!)).
  log_k <- sum(lf[row_tot + 1]) + sum(lf[col_tot + 1]) - lf[n + 1]
  log_thresh <- log_k - sum(lf[dat + 1]) + log1p(tie_tol)

  # col_suffix[j]: total of columns j..n_cols.
  col_suffix <- c(rev(cumsum(rev(col_tot))), 0)

  t_max <- (m - 1) * (n_cols - 1)
  # First path position of the last free column. With two rows that
  # column holds one cell and the exact solver would cost more than
  # it saves, so it is never used.
  t_last <- if (m > 2) (m - 1) * (n_cols - 2) + 1 else t_max + 2
  a_last <- col_tot[n_cols - 1]  # total of the last free column

  # ---- Working state ---------------------------------------------------

  row_res <- row_tot  # residual row totals; the last row's is not kept
  col_res <- col_tot  # residual column totals
  # Per column, set on entering it: the total of the later columns
  # and their bound (each spread evenly over m cells).
  col_rest <- numeric(n_cols)
  col_later <- numeric(n_cols)

  # The current last-column problem: residual rows (descending),
  # their suffix sums, the second rows of tied pairs, the two bound
  # tables, and the base log-weight and threshold.
  rho <- numeric(m)
  rsuf <- numeric(m + 1)
  pair2 <- logical(m + 1)
  vmax <- NULL
  vmin <- NULL
  base2 <- 0
  thr2 <- 0
  memo <- new.env(hash = TRUE)

  counts <- c(nodes = 0, children = 0, descents = 0, lastcol = 0,
    tables = 0)

  # The p-value is a compensated (Neumaier) sum: up to about 1e8
  # masses of very different sizes are added, and a plain sum drifts.
  p_sum <- 0
  p_comp <- 0
  add_mass <- function(x) {
    total <- p_sum + x
    if (abs(p_sum) >= abs(x)) {
      p_comp <<- p_comp + ((p_sum - total) + x)
    } else {
      p_comp <<- p_comp + ((x - total) + p_sum)
    }
    p_sum <<- total
  }

  # ---- Small helpers ---------------------------------------------------

  # log choose(n, k), -Inf outside the valid range; vectorized in k.
  lch <- function(n, k) {
    ok <- k >= 0 & n >= 0 & k <= n
    out <- rep(-Inf, length(k))
    out[ok] <- lf[n + 1] - lf[k[ok] + 1] - lf[n - k[ok] + 1]
    out
  }

  # ---- Upper bounds above the last free column -------------------------
  #
  # Each bound is the largest value of -sum(log(y!)) over a set of
  # cells with a given total. The function -log(y!) is concave, so
  # the sum is largest when the cells are as equal as the constraints
  # allow.

  # Largest -sum(log(y!)) when `budget` is split into cells y with
  # 0 <= y[t] <= caps[t] (caps ascending): saturate the small caps,
  # then split the rest evenly. -Inf if the caps cannot hold the
  # budget.
  water_fill <- function(budget, caps) {
    q <- length(caps)
    if (q == 0) {
      return(if (budget == 0) 0 else -Inf)
    }
    bound <- 0
    for (t in seq_len(q)) {
      cells_left <- q - t + 1
      level <- budget %/% cells_left
      if (caps[t] <= level) {
        bound <- bound - lf[caps[t] + 1]
        budget <- budget - caps[t]
      } else {
        extra <- budget %% cells_left
        return(bound - (cells_left - extra) * lf[level + 1] -
          extra * lf[level + 2])
      }
    }
    if (budget == 0) bound else -Inf
  }

  # The same with no caps: `total` split evenly over q cells.
  balanced_split <- function(q, total) {
    if (q <= 0) {
      return(if (total == 0) 0 else -Inf)
    }
    level <- total %/% q
    extra <- total %% q
    -((q - extra) * lf[level + 1] + extra * lf[level + 2])
  }

  # ---- Exact last free column ------------------------------------------
  #
  # At the start of the last free column the rest of the table is an
  # m x 2 problem: row k has rho[k] units left, of which y[k] go to
  # this column and the rest to the last column, and the y[k] sum to
  # a_last. The log-probability of a completion is
  #
  #     base2 + sum over k of h(k, y[k]),  h(k, y) = log choose(rho[k], y).

  h <- function(k, y) {
    lf[rho[k] + 1] - lf[y + 1] - lf[rho[k] - y + 1]
  }

  # One backward pass over the rows. vx[k, b + 1] and vn[k, b + 1]
  # are the largest and smallest values of sum(h) over rows k..m when
  # those rows share b units. Only the budgets a search can reach are
  # filled; the rest stay NA.
  build_extremes <- function() {
    vx <- matrix(NA_real_, m + 1, a_last + 1)
    vn <- vx
    vx[m + 1, 1] <- 0
    vn[m + 1, 1] <- 0
    for (k in m:1) {
      b_lo <- max(0, a_last - rsuf[1] + rsuf[k])
      b_hi <- min(a_last, rsuf[k])
      for (b in seq.int(b_lo, b_hi)) {
        y <- seq.int(max(0, b - rsuf[k + 1]), min(rho[k], b))
        hy <- h(k, y)
        vx[k, b + 1] <- max(hy + vx[k + 1, b - y + 1])
        vn[k, b + 1] <- min(hy + vn[k + 1, b - y + 1])
      }
    }
    list(vx = vx, vn = vn)
  }

  # Depth-first search over rows k..m with b units left and q the sum
  # of h over the rows above. Each child is settled by the exact
  # bounds where possible:
  #
  #   q + h + largest  <= thr2   every completion is in S: add the
  #                              subtree's mass, which is one binomial
  #                              coefficient (Vandermonde);
  #   q + h + smallest >  thr2   every completion is in U: drop it;
  #   otherwise                  go down one row.
  #
  # Rows with equal residuals are interchangeable. They are adjacent
  # (rho is sorted) and are taken in disjoint pairs (k - 1, k), with
  # pair2[k] set for the second row. Only y[k] <= y[k - 1] is
  # enumerated, and a pair with y[k] < y[k - 1] counts twice; `prev`
  # is y[k - 1] and `wgt` the weight collected so far. When a subtree
  # is added just after the first row of a pair, the second row is
  # summed explicitly under the same constraint.
  last_dfs <- function(k, b, q, prev, wgt) {
    lo <- max(0, b - rsuf[k + 1])
    hi <- min(rho[k], b)
    second <- pair2[k]
    if (second && prev < hi) {
      hi <- prev
    }
    if (lo > hi) {
      return(invisible(NULL))
    }
    part <- 0  # masses added by this call, passed on once at the end
    for (y in seq.int(lo, hi)) {
      wy <- if (second && y < prev) 2 * wgt else wgt
      v <- q + h(k, y)
      b2 <- b - y
      if (v + vmax[k + 1, b2 + 1] <= thr2) {
        if (pair2[k + 1]) {
          z_lo <- max(0, b2 - rsuf[k + 2])
          z_hi <- min(rho[k + 1], b2, y)
          if (z_lo <= z_hi) {
            z <- seq.int(z_lo, z_hi)
            part <- part + wy * sum(ifelse(z < y, 2, 1) *
              exp(base2 + v + h(k + 1, z) + lch(rsuf[k + 2], b2 - z)))
          }
        } else {
          part <- part + wy * exp(base2 + v + lch(rsuf[k + 1], b2))
        }
      } else if (v + vmin[k + 1, b2 + 1] > thr2) {
        # whole subtree in U
      } else {
        last_dfs(k + 1, b2, v, y, wy)
      }
    }
    add_mass(part)
  }

  # Three rows need no tables. With row 1 placed, rows 2 and 3 form a
  # 2 x 2 table: its log-probability is largest at the hypergeometric
  # mode and smallest at one of the two ends.
  last_three <- function() {
    for (y1 in seq.int(max(0, a_last - rsuf[2]), min(rho[1], a_last))) {
      v1 <- h(1, y1)
      b <- a_last - y1
      lo <- max(0, b - rho[3])
      hi <- min(rho[2], b)
      mode <- ((b + 1) * (rho[2] + 1)) %/% (rho[2] + rho[3] + 2)
      mode <- min(max(mode, lo), hi)
      if (v1 + h(2, mode) + h(3, b - mode) <= thr2) {
        add_mass(exp(base2 + v1 + lch(rsuf[2], b)))
        next
      }
      if (min(v1 + h(2, lo) + h(3, b - lo),
              v1 + h(2, hi) + h(3, b - hi)) > thr2) {
        next
      }
      y2 <- seq.int(lo, hi)
      v <- v1 + h(2, y2) + h(3, b - y2)
      add_mass(sum(exp(base2 + v[v <= thr2])))
    }
  }

  # Sets up and solves the last-column problem of the current node.
  # placed_lp is -sum(log(cell!)) over the free cells placed, det_lp
  # is sum(log(cell!)) over the last-row cells of the closed columns,
  # and lm is the log prefix mass of the node.
  last_column <- function(placed_lp, lm, det_lp) {
    # The last row's residual: its total less its cells in the closed
    # columns, which are those columns' leftovers.
    frozen <- sum(col_res[seq_len(n_cols - 2)])
    last <- row_tot[m] - frozen
    if (last < 0) {
      return(invisible(NULL))
    }
    counts['lastcol'] <<- counts['lastcol'] + 1
    # The problem is symmetric in its rows: sorting them makes tied
    # rows adjacent and lets problems that differ only in row order
    # share one pair of tables.
    rho <<- sort(c(row_res[-m], last), decreasing = TRUE)
    for (i in 2:m) {
      pair2[i] <<- rho[i] == rho[i - 1] && !pair2[i - 1]
    }
    rsuf <<- c(rev(cumsum(rev(rho))), 0)
    base2 <<- log_k + placed_lp - det_lp - sum(lf[rho + 1])
    thr2 <<- log_thresh - base2
    if (m == 3) {
      last_three()
      return(invisible(NULL))
    }
    # The row sum is fixed, so the first m - 1 sorted values are the
    # key.
    key <- paste(rho[-m], collapse = ',')
    tab <- memo[[key]]
    if (is.null(tab)) {
      tab <- build_extremes()
      memo[[key]] <- tab
      counts['tables'] <<- counts['tables'] + 1
    }
    vmax <<- tab$vx
    vmin <<- tab$vn
    if (vmax[1, a_last + 1] <= thr2) {
      add_mass(exp(lm))  # every completion in S
    } else if (vmin[1, a_last + 1] <= thr2) {
      last_dfs(1, a_last, 0, 0, 1)
    }
    invisible(NULL)
  }

  # ---- The tree above the last free column -----------------------------
  #
  # traverse() handles the node at path position t: it tests each
  # value x of the free cell (i, j) and enters the children that no
  # bound settles.
  #
  #   placed_lp  -sum(log(cell!)) over the free cells placed;
  #   lm         log prefix mass of the node;
  #   rem_pop    population of the next hypergeometric term: within a
  #              column, the units of this and later columns not yet
  #              claimed by the rows above;
  #   det_lp     sum(log(cell!)) over the last-row cells of the
  #              columns already closed. Those cells are determined,
  #              never placed, and every completion pays for them.
  traverse <- function(t, placed_lp, lm, rem_pop, det_lp) {
    if (t == t_last) {
      last_column(placed_lp, lm, det_lp)
      return(invisible(NULL))
    }
    i <- (t - 1) %% (m - 1) + 1
    j <- (t - 1) %/% (m - 1) + 1

    if (i == 1) {
      later_cols <- col_res[seq.int(j + 1, n_cols)]
      col_rest[j] <<- sum(later_cols)
      col_later[j] <<- sum(vapply(later_cols,
        function(total) balanced_split(m, total), 0))
      rem_pop <- col_suffix[j]
    }
    counts['nodes'] <<- counts['nodes'] + 1
    # Row i must leave no more than the later columns can take.
    x_lo <- max(0, row_res[i] - col_rest[j])
    x_hi <- min(row_res[i], col_res[j])
    if (x_lo > x_hi) {
      return(invisible(NULL))
    }
    xs <- seq.int(x_lo, x_hi)

    # Log prefix mass of every child: one hypergeometric term each.
    lm_child <- lm - lch(rem_pop, row_res[i]) + lch(col_res[j], xs) +
      lch(rem_pop - col_res[j], row_res[i] - xs)

    # Constants of the water-filling bound: the rows below i in this
    # column, as caps in ascending order, and the later columns.
    caps <- sort(row_res[seq.int(i + 1, m)])
    node_const <- log_k + placed_lp - det_lp + col_later[j]

    # U2, the two-column reduction, is tried only when water-filling
    # fails to skip a child. The later columns are merged into one:
    # a row that keeps r units for them is bounded by the even split
    # of r over those n_later columns. The current column keeps its
    # total, and the rows below i are filled one unit at a time, each
    # unit going to the row where it costs least (the costs are
    # concave, so this greedy order is exact). gain[K + 1] is the
    # value of the best fill of K units relative to none; the child
    # with value x needs K = col_res[j] - x. Children are scanned in
    # increasing x, so the first request is the largest. The last
    # row's residual is not kept, so it is recovered from the column
    # totals.
    n_later <- n_cols - j
    u2_ready <- FALSE
    u2_const <- 0
    res <- NULL   # residuals of all m rows
    gain <- 0
    units <- NULL  # per row, the next unit to place
    u2_extend <- function(k_need) {
      if (!u2_ready) {
        last <- sum(col_res[seq.int(j, n_cols)]) - sum(row_res[-m])
        res <<- c(row_res[-m], last)
        other <- sum(vapply(res[-i],
          function(r) balanced_split(n_later, r), 0))
        u2_const <<- log_k + placed_lp - det_lp + other
        units <<- rep(1, m)
        u2_ready <<- TRUE
      }
      while (length(gain) - 1 < k_need) {
        best <- -Inf
        best_row <- 0
        for (a in seq.int(i + 1, m)) {
          u <- units[a]
          if (u > res[a]) {
            next
          }
          inc <- -(lf[u + 1] - lf[u]) +
            balanced_split(n_later, res[a] - u) -
            balanced_split(n_later, res[a] - u + 1)
          if (inc > best) {
            best <- inc
            best_row <- a
          }
        }
        if (best_row == 0) {
          gain[length(gain) + 1] <<- -Inf
        } else {
          gain[length(gain) + 1] <<- gain[length(gain)] + best
          units[best_row] <<- units[best_row] + 1
        }
      }
    }

    seen_live <- FALSE
    for (idx in seq_along(xs)) {
      x <- xs[idx]
      counts['children'] <<- counts['children'] + 1
      # Skip by the prefix mass: it bounds every table below.
      if (lm_child[idx] <= log_thresh) {
        add_mass(exp(lm_child[idx]))
        next
      }
      # Last free cell: the prefix mass is the table's probability,
      # so a child that passed the test above is in U.
      if (t == t_max) {
        next
      }
      bound <- node_const - lf[x + 1] + water_fill(col_res[j] - x, caps)
      if (bound > log_thresh) {
        left <- col_res[j] - x
        u2_extend(left)
        u2 <- u2_const - lf[x + 1] +
          balanced_split(n_later, row_res[i] - x) + gain[left + 1]
        bound <- min(bound, u2)
      }
      if (bound <= log_thresh) {
        if (seen_live) {
          # Concavity: every later child is skipped too.
          for (mass in exp(lm_child[idx:length(xs)])) {
            add_mass(mass)
          }
          break
        }
        add_mass(exp(lm_child[idx]))
        next
      }
      seen_live <- TRUE
      counts['descents'] <<- counts['descents'] + 1
      before <- row_res[i]
      row_res[i] <<- before - x
      col_res[j] <<- col_res[j] - x
      # Closing column j fixes its leftover as the last-row cell.
      det_child <- if (i == m - 1) det_lp + lf[col_res[j] + 1] else det_lp
      traverse(t + 1, placed_lp - lf[x + 1], lm_child[idx],
        rem_pop - before, det_child)
      row_res[i] <<- before
      col_res[j] <<- col_res[j] + x
    }
    invisible(NULL)
  }

  traverse(1, 0, 0, n, 0)

  # Rounding can carry a sum of masses slightly past 1.
  p <- min(1, p_sum + p_comp)
  if (stats) list(p = p, counts = counts) else p
}

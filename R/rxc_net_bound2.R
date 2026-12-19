# rxc_net_bound2.R
#
# Pure R version of src/rxc_net_bound2.cpp, version 5 of the readable
# network kernel for Fisher's exact test in m x c tables. It follows
# the C++ file function for function, so that the algorithm can be
# read and run without a compiler. It is a reference implementation,
# not a fast one.
#
# ---- The problem -------------------------------------------------------
#
# Given a table with fixed row and column totals, the p-value is the
# total probability of all tables with those totals that are no more
# probable than the observed one. Up to a constant K that is the same
# for every table, the probability of a table is its weight
#
#     weight(table) = prod over cells of 1 / cell!
#
# so everything is done with log-weights, -sum(log(cell!)). A table
# is in the significance region S when its log-weight is at most that
# of the observed table (plus a small tie tolerance); this cutoff is
# called `room` below.
#
# ---- The algorithm -----------------------------------------------------
#
# The table is filled one column at a time.
#
#   state    The row totals still to be placed after some columns,
#            sorted ascending. Partial tables that leave the same
#            state have the same possible completions, so they are
#            handled together. All states after the same number of
#            columns form a layer.
#   class    Partial tables that reach a state with the same
#            accumulated log-weight q. A class is stored as the pair
#            (q, count); the classes of a state are kept sorted by q.
#   fill     One way of placing a column's total over the rows. A
#            fill of log-weight w leads from a state to a child state
#            in the next layer.
#   future   Bounds hi and lo on the log-weight the remaining columns
#            can add to a state, and the log of the total weight of
#            all its completions (`mass`), which has a closed form.
#
# For a fill of log-weight w into a child with future (hi, lo, mass),
# each class of the parent falls into one of three groups:
#
#   q + w + hi <= room   every completion is in S: add the class's
#                        whole mass to the p-value;
#   q + w + lo >  room   no completion is in S: drop the class;
#   otherwise            undecided: carry the class to the child.
#
# Because the classes are sorted by q, the three groups are three
# consecutive runs, found by two binary searches.
#
# Two further steps come from tree algorithms:
#
#   * When two columns are left, the fills of the next column are not
#     enumerated one by one. An exact search over that column settles
#     whole groups of fills at once (two_column_finish()).
#   * Above that, a column fill is built row by row. If a bound shows
#     that every completion of a partial fill puts every class in S,
#     the whole group is added in closed form and its child states
#     are never built (fill_column()).
#
# ---- Conventions in this file ------------------------------------------
#
#   * Vectors indexed by a count v (lf, lg, es) hold the value for v
#     at position v + 1, because R vectors start at 1.
#   * Matrices indexed by (row k, units b) use position [k, b + 1].
#   * Suffix-sum vectors over rows have m + 1 entries; entry i is the
#     sum over rows i..m and entry m + 1 is the empty sum, 0.
#   * Results are accumulated in the environment `acc`; the state
#     being processed is described by the environment `st`. Helper
#     functions are closures that read both.
#
# ---- Differences from the C++ file -------------------------------------
#
# None of these changes a p-value beyond rounding.
#
#   * State keys are character strings in an environment, so there is
#     no limit of 64 bits on the packed residual rows.
#   * Log factorials come from lgamma().
#   * A run of carried classes is always merged in full (the C++ file
#     inserts short runs one class at a time, for speed).
#   * Both layers are rebuilt for every column instead of reused.
#   * The input is validated here.

#' Fisher's exact test for an m x c table: network kernel in pure R
#'
#' Computes the p-value of Fisher's exact test of independence in an
#' m x c contingency table by the network algorithm of Mehta and Patel
#' (1983), as implemented in `src/rxc_net_bound2.cpp`. The result
#' matches `stats::fisher.test()` to about 1e-13.
#'
#' @param dat A numeric matrix of non-negative whole numbers, without
#'   missing values.
#' @param stats If `TRUE`, also return work counters per layer.
#'
#' @return If `stats` is `FALSE`, the p-value. If `TRUE`, a list with
#'   elements `p` and `layers`, a data frame with one row per column
#'   and the states built and reached, the classes after merging and
#'   the classes carried in.
#'
#' @examples
#' x <- matrix(c(2, 0, 1, 1, 3, 1, 1, 0, 3), nrow = 3)
#' .rxc_net_bound2(x)
#' stats::fisher.test(x)$p.value
#'
#' @keywords internal
#' @noRd
.rxc_net_bound2 <- function(dat, stats = FALSE) {
  # Relative tolerance within which a table counts as equally
  # probable as the observed one; the value used by fisher.test().
  tie_tol <- 3.45254e-7
  # Classes whose log-weights differ by less than this are merged.
  merge_tol <- 1e-10

  # ---- Input and margins -----------------------------------------------

  stopifnot(
    'dat must be a numeric matrix' = is.matrix(dat) && is.numeric(dat),
    'dat must not contain NA' = !anyNA(dat),
    'dat entries must be non-negative' = all(dat >= 0),
    'dat entries must be whole numbers' = all(dat == round(dat))
  )

  # Empty rows and columns carry no information and are dropped. With
  # fewer than two rows or columns only one table is possible.
  rows <- unname(rowSums(dat))
  cols <- unname(colSums(dat))
  rows <- rows[rows > 0]
  cols <- cols[cols > 0]
  if (length(rows) < 2 || length(cols) < 2) {
    return(if (stats) list(p = 1) else 1)
  }

  # The test is symmetric in rows and columns. The shorter margin is
  # taken as the rows, because the state has one entry per row. Rows
  # ascending make the initial state sorted; columns ascending fill
  # the small columns first.
  if (length(rows) > length(cols)) {
    swap <- rows
    rows <- cols
    cols <- swap
  }
  rows <- sort(rows)
  cols <- sort(cols)
  m <- length(rows)
  n_cols <- length(cols)
  n <- sum(rows)

  # ---- Tables and constants --------------------------------------------

  lf <- lgamma(0:(n + 1) + 1)  # log(v!) at position v + 1
  lg <- log(0:(n + 1))         # log(v) at position v + 1

  # log K, with K = prod(row totals!) prod(column totals!) / n!. The
  # probability of a table is K times its weight.
  log_k <- sum(lf[rows + 1]) + sum(lf[cols + 1]) - lf[n + 1]

  # A table is in S when its log-weight is at most `room`: the
  # log-weight of the observed table plus the tie tolerance.
  room <- log1p(tie_tol) - sum(lf[dat + 1])

  # Results: the p-value and, per layer, work counters.
  acc <- new.env()
  acc$p <- 0
  acc$built <- numeric(n_cols)
  acc$reached <- numeric(n_cols)
  acc$classes <- numeric(n_cols)
  acc$carried <- numeric(n_cols)

  # ---- Small helpers ---------------------------------------------------

  # log(exp(a) + exp(b)) for finite b; a may be -Inf.
  log_add <- function(a, b) {
    if (a < b) {
      return(b + log1p(exp(a - b)))
    }
    return(a + log1p(exp(b - a)))
  }

  # Number of classes with q <= cut, for q sorted ascending. This is
  # the binary search that splits the classes into runs.
  count_at_most <- function(q, cut) {
    return(findInterval(cut, q))
  }

  # Sum of x over positions i..m, for every i, with a final 0.
  suffix_sums <- function(x) {
    return(c(rev(cumsum(rev(x))), 0))
  }

  # ---- Bounds on the future of a state ---------------------------------
  #
  # Each bound solves a simplified problem in closed form. An upper
  # bound may be too large and a lower bound too small; that never
  # changes the p-value, it only carries more classes forward.

  # Largest -sum(log(y!)) when `total` is split into cells y with
  # 0 <= y[t] <= caps[t] (caps ascending). The sum is largest when the
  # cells are as equal as the caps allow: saturate the small caps,
  # then split the rest evenly.
  water_fill <- function(total, caps) {
    value <- 0
    remaining <- total
    n_caps <- length(caps)
    for (t in seq_len(n_caps)) {
      cells_left <- n_caps - t + 1
      level <- remaining %/% cells_left
      if (caps[t] <= level) {
        value <- value - lf[caps[t] + 1]
        remaining <- remaining - caps[t]
      } else {
        # No remaining cap binds: `extra` cells get level + 1.
        extra <- remaining %% cells_left
        return(value - (cells_left - extra) * lf[level + 1] -
                 extra * lf[level + 2])
      }
    }
    return(if (remaining == 0) value else -Inf)
  }

  # Largest -sum(log(y!)) when `total` is split over k cells with no
  # caps: an even split. Vectorized over `total`.
  even_split <- function(total, k) {
    base <- total %/% k
    extra <- total %% k
    return(-((k - extra) * lf[base + 1] + extra * lf[base + 2]))
  }

  # Largest sum(log(y!)) when `total` is split into cells y with
  # 0 <= y[t] <= caps[t] (caps ascending). The sum is largest when the
  # total is concentrated: fill the largest caps first.
  concentrate <- function(total, caps) {
    value <- 0
    remaining <- total
    for (t in rev(seq_along(caps))) {
      take <- min(caps[t], remaining)
      value <- value + lf[take + 1]
      remaining <- remaining - take
      if (remaining == 0) break
    }
    return(value)
  }

  # Exact largest log-weight when two columns are left: the maximum of
  # sum_i [-log(y_i!) - log((r_i - y_i)!)] over y with sum(y) = a.
  # The objective is separable and concave, so a point that no
  # exchange of one unit between two rows improves is the maximum.
  two_column_max <- function(r, a) {
    # Start from the proportional allocation, rounded down.
    y <- (a * r) %/% sum(r)
    unplaced <- a - sum(y)
    repeat {
      # Gain in log-weight from one more unit in a row (`up`) and from
      # one unit fewer (`down`); -Inf where the move is impossible.
      up <- ifelse(y < r, lg[r - y + 1] - lg[y + 2], -Inf)
      down <- ifelse(y > 0, lg[y + 1] - lg[r - y + 2], -Inf)
      best_up <- which.max(up)
      best_down <- which.max(down)
      if (unplaced > 0) {
        y[best_up] <- y[best_up] + 1
        unplaced <- unplaced - 1
        next
      }
      # Move a unit from best_down to best_up only if that gains. The
      # test up + down > 0 is done exactly, on integers:
      # (r_i - y_i) y_j > (y_i + 1)(r_j - y_j + 1).
      lhs <- (r[best_up] - y[best_up]) * y[best_down]
      rhs <- (y[best_up] + 1) * (r[best_down] - y[best_down] + 1)
      if (best_up == best_down || lhs <= rhs) break
      y[best_up] <- y[best_up] + 1
      y[best_down] <- y[best_down] - 1
    }
    return(-sum(lf[y + 1] + lf[r - y + 1]))
  }

  # The future of a state r at column `col` (the next one to fill).
  # Returns c(hi, lo, mass):
  #   hi, lo  bounds on the log-weight the columns col.. can add;
  #   mass    log of the summed weight of all completions, which is
  #           R! / (prod r_i! prod c_j!) over the residual rows and
  #           the remaining columns (R = sum of r).
  future_bounds <- function(col, r) {
    cols_left <- cols[col:n_cols]
    n_left <- length(cols_left)  # >= 2: the last layer is not stored
    mass <- lf[sum(r) + 1] - sum(lf[r + 1]) - sum(lf[cols_left + 1])

    if (n_left == 2) {
      hi <- two_column_max(r, cols[col])
    } else {
      # Two relaxations: keep the column totals and the row caps, or
      # keep the row totals only. The smaller bound is the tighter.
      by_column <- sum(vapply(cols_left, water_fill, numeric(1), caps = r))
      by_row <- sum(even_split(r, n_left))
      hi <- min(by_column, by_row)
    }

    # Two concentration bounds; the larger is the tighter.
    by_column <- -sum(vapply(cols_left, concentrate, numeric(1), caps = r))
    by_row <- -sum(vapply(r, concentrate, numeric(1), caps = cols_left))
    lo <- max(by_column, by_row)

    return(c(hi = hi, lo = lo, mass = mass))
  }

  # ---- Layers ----------------------------------------------------------

  # A layer holds the states reached after the same number of
  # columns. State number `id` has residual rows state[[id]], future
  # future[[id]] and classes (q[[id]], count[[id]]), with q ascending.
  # `ids` maps a state's key to its number.
  new_layer <- function() {
    layer <- new.env()
    layer$ids <- new.env(hash = TRUE)
    layer$state <- list()
    layer$future <- list()
    layer$q <- list()
    layer$count <- list()
    return(layer)
  }

  # Number of `state` in `layer`, creating it on first visit. A state
  # is built only when some fill leads to it, so states that the
  # forward pass never reaches cost nothing.
  state_id <- function(layer, col, state) {
    key <- paste(state, collapse = ',')
    id <- layer$ids[[key]]
    if (!is.null(id)) {
      return(id)
    }
    id <- length(layer$state) + 1
    layer$ids[[key]] <- id
    layer$state[[id]] <- state
    layer$future[[id]] <- future_bounds(col, state)
    layer$q[[id]] <- numeric(0)
    layer$count[[id]] <- numeric(0)
    acc$built[col] <- acc$built[col] + 1
    return(id)
  }

  # Merges a run of classes (run_q ascending) into the classes of
  # state `id`. Classes whose q is within merge_tol of the first of
  # their group are the same class up to rounding: their counts add.
  merge_run <- function(layer, id, run_q, run_count) {
    q <- c(layer$q[[id]], run_q)
    count <- c(layer$count[[id]], run_count)
    ord <- order(q)  # stable: existing classes come first among equals
    q <- q[ord]
    count <- count[ord]

    n_kept <- 0
    for (i in seq_along(q)) {
      if (n_kept > 0 && q[i] - q[n_kept] < merge_tol) {
        count[n_kept] <- count[n_kept] + count[i]
      } else {
        n_kept <- n_kept + 1
        q[n_kept] <- q[i]
        count[n_kept] <- count[i]
      }
    }
    layer$q[[id]] <- q[seq_len(n_kept)]
    layer$count[[id]] <- count[seq_len(n_kept)]
    return(invisible(NULL))
  }

  # ---- Processing one state --------------------------------------------
  #
  # `st` describes the state being processed. It is filled in by the
  # main loop before any of the functions below is called:
  #
  #   st$col        column being filled
  #   st$next_layer layer of the child states
  #   st$state      residual rows of the state
  #   st$q, st$count  its classes
  #   st$cum        cum[k + 1] = log of the summed probability mass of
  #                 the first k classes: log sum(count * exp(q)) + log K
  #   st$suffix     suffix sums of st$state
  #   st$sum_lf     suffix sums of log(state!)
  #   st$y          the fill under construction (one entry per row)
  #
  # and, above the last two columns only:
  #
  #   st$es         es[v + 1]: even split of v over the later columns
  #   st$up_rest    suffix sums of the even split of each row over all
  #                 remaining columns
  #   st$tail_mass  log(R'!) - sum(log(later column totals!)), with R'
  #                 the total left after this column
  st <- new.env()

  # One transition: the fill st$y (log-weight w, standing for `mult`
  # interchangeable fills) leads to child `child_id`. Splits the
  # classes into added, dropped and carried.
  classify <- function(child_id, w, mult) {
    future <- st$next_layer$future[[child_id]]
    # Classes 1..n_added are in S whatever the completion; classes
    # above n_kept are outside S whatever the completion.
    n_added <- count_at_most(st$q, room - w - future[['hi']])
    n_kept <- count_at_most(st$q, room - w - future[['lo']])

    if (n_added > 0) {
      acc$p <- acc$p +
        mult * exp(st$cum[n_added + 1] + w + future[['mass']])
    }
    if (n_kept > n_added) {
      run <- (n_added + 1):n_kept
      merge_run(st$next_layer, child_id, st$q[run] + w,
                st$count[run] * mult)
      acc$carried[st$col + 1] <- acc$carried[st$col + 1] + length(run)
    }
    return(invisible(NULL))
  }

  # Number of distinct fills that the representative fill st$y stands
  # for, counting rows 1..len only. Rows with equal residual totals
  # are interchangeable, so only fills with y non-increasing within
  # such a group are enumerated; a group of g rows whose y values
  # form runs of equal values of lengths l_1, l_2, ... stands for
  # g! / (l_1! l_2! ...) fills. `len` must end a group.
  multiplicity <- function(len) {
    state <- st$state
    y <- st$y
    numerator <- 1
    denominator <- 1
    group_size <- 1
    run_length <- 1
    for (i in seq_len(len)[-1]) {
      same_group <- state[i] == state[i - 1]
      if (same_group && y[i] == y[i - 1]) {
        run_length <- run_length + 1
      } else {
        denominator <- denominator * factorial(run_length)
        run_length <- 1
      }
      if (same_group) {
        group_size <- group_size + 1
      } else {
        numerator <- numerator * factorial(group_size)
        group_size <- 1
      }
    }
    # Close the last group and its last run.
    return(numerator * factorial(group_size) /
             (denominator * factorial(run_length)))
  }

  # Enumerates the fills of column st$col, row by row.
  #
  # On entry rows 1..i-1 are placed, in st$y:
  #   left    units of the column still to place in rows i..m;
  #   w       log-weight of the placed cells, -sum(log(y!));
  #   up      upper bound on the log-weight the residuals of rows
  #           1..i-1 can reach in the later columns (even split);
  #   lf_res  sum(log(residual!)) over rows 1..i-1.
  #
  # Group settlement: w + up + st$up_rest[i] bounds the log-weight of
  # every table that extends this partial fill. If even the class
  # with the largest q stays in S under that bound, every class does,
  # for every completion, and the whole group is added in closed form
  # instead of being enumerated. The test is made only at the start
  # of a group of tied rows, where the multiplicity of the placed
  # rows is defined.
  fill_column <- function(i, left, w, up, lf_res) {
    state <- st$state
    q_max <- st$q[length(st$q)]
    log_mass_all <- st$cum[length(st$cum)]  # all classes together

    if (i > m) {
      # A complete fill (left is 0 by construction of the ranges).
      mult <- multiplicity(m)
      if (q_max <= room - (w + up)) {
        # Even-split bound alone settles every class: add them with
        # the child's closed-form mass, without building the child.
        acc$p <- acc$p +
          mult * exp(log_mass_all + w + st$tail_mass - lf_res)
      } else {
        child <- sort(state - st$y)
        child_id <- state_id(st$next_layer, st$col + 1, child)
        classify(child_id, w, mult)
      }
      return(invisible(NULL))
    }

    starts_group <- i > 1 && state[i] != state[i - 1]
    if (starts_group && q_max <= room - (w + up + st$up_rest[i])) {
      # Mass of all completions: Vandermonde's convolution over the
      # rest of this column, C(R_i, left) / prod_{j >= i} r_j!, times
      # the mass of all tables on the later columns.
      rows_left <- st$suffix[i]
      log_completions <- lf[rows_left + 1] - lf[left + 1] -
        lf[rows_left - left + 1] - st$sum_lf[i]
      acc$p <- acc$p + multiplicity(i - 1) *
        exp(log_mass_all + w + st$tail_mass - lf_res + log_completions)
      return(invisible(NULL))
    }

    # Row i takes v units: enough that rows i+1..m can take the rest,
    # at most its residual total, and, within a group of tied rows,
    # at most the previous row's value (fills up to symmetry).
    v_min <- max(0, left - st$suffix[i + 1])
    v_max <- min(state[i], left)
    if (i > 1 && state[i] == state[i - 1]) {
      v_max <- min(v_max, st$y[i - 1])
    }
    for (v in seq(v_min, length.out = max(0, v_max - v_min + 1))) {
      st$y[i] <- v
      residual <- state[i] - v
      fill_column(i + 1, left - v, w - lf[v + 1],
                  up + st$es[residual + 1], lf_res + lf[residual + 1])
    }
    return(invisible(NULL))
  }

  # Finishes a state that has two columns left, with `a` units in the
  # first of them. Filling that column fixes the whole table, so each
  # fill y has an exact log-weight sum_k h_k(y_k), with
  # h_k(y) = -log(y!) - log((r_k - y)!).
  #
  # A backward pass tabulates, for rows k..m sharing b units:
  #   hi[k, b + 1], lo[k, b + 1]  exact max and min of sum h;
  #   mass[k, b + 1]              log of the sum over those
  #                               completions of exp(sum h), which is
  #                               log C(R_k, b) - sum_{i >= k} log r_i!.
  # A depth-first search over the rows then stops at the first node
  # where no class is undecided.
  two_column_finish <- function(a) {
    r <- st$state
    suffix <- st$suffix
    hi <- matrix(-Inf, m + 1, a + 1)
    lo <- matrix(Inf, m + 1, a + 1)
    mass <- matrix(-Inf, m + 1, a + 1)
    # Past the last row nothing is left to place.
    hi[m + 1, 1] <- 0
    lo[m + 1, 1] <- 0
    mass[m + 1, 1] <- 0

    for (k in m:1) {
      # Units that rows k..m can be asked to share.
      b_min <- max(0, a - (suffix[1] - suffix[k]))
      b_max <- min(a, suffix[k])
      for (b in seq(b_min, length.out = max(0, b_max - b_min + 1))) {
        y <- max(0, b - suffix[k + 1]):min(r[k], b)  # values of row k
        h <- -lf[y + 1] - lf[r[k] - y + 1]
        hi[k, b + 1] <- max(h + hi[k + 1, b - y + 1])
        lo[k, b + 1] <- min(h + lo[k + 1, b - y + 1])
        mass[k, b + 1] <- lf[suffix[k] + 1] - lf[b + 1] -
          lf[suffix[k] - b + 1] - st$sum_lf[k]
      }
    }

    # Rows 1..k-1 are placed with log-weight `past`; rows k..m share b
    # units.
    search <- function(k, b, past) {
      n_added <- count_at_most(st$q, room - past - hi[k, b + 1])
      n_kept <- count_at_most(st$q, room - past - lo[k, b + 1])
      if (n_added == n_kept) {
        # No class is undecided: the first n_added are in S for every
        # completion below this node, the others for none.
        if (n_added > 0) {
          acc$p <- acc$p +
            exp(st$cum[n_added + 1] + past + mass[k, b + 1])
        }
        return(invisible(NULL))
      }

      y <- max(0, b - suffix[k + 1]):min(r[k], b)
      if (k == m - 1) {
        # Two rows left: each value of row k fixes the table, so its
        # log-weight is exact and one search settles it.
        weight <- past - lf[y + 1] - lf[r[k] - y + 1] - lf[b - y + 1] -
          lf[r[k + 1] - (b - y) + 1]
        n_in <- count_at_most(st$q, room - weight)
        some <- n_in > 0
        acc$p <- acc$p + sum(exp(st$cum[n_in[some] + 1] + weight[some]))
        return(invisible(NULL))
      }
      for (y_k in y) {
        search(k + 1, b - y_k, past - lf[y_k + 1] - lf[r[k] - y_k + 1])
      }
      return(invisible(NULL))
    }
    search(1, a, 0)
    return(invisible(NULL))
  }

  # ---- Main loop -------------------------------------------------------

  # The first layer has one state, the row totals, holding one class:
  # the empty partial table, with log-weight 0 and count 1.
  layer <- new_layer()
  root <- state_id(layer, 1, rows)
  layer$q[[root]] <- 0
  layer$count[[root]] <- 1

  for (col in seq_len(n_cols - 1)) {
    st$col <- col
    st$next_layer <- new_layer()
    n_left <- n_cols - col + 1  # columns left, this one included
    last_two <- n_left == 2
    if (!last_two) {
      st$es <- even_split(0:rows[m], n_left - 1)
    }

    for (id in seq_along(layer$state)) {
      if (length(layer$q[[id]]) == 0) next  # built but never reached
      st$q <- layer$q[[id]]
      st$count <- layer$count[[id]]
      if (!all(is.finite(st$count))) {
        stop('class count overflow', call. = FALSE)
      }
      acc$reached[col] <- acc$reached[col] + 1
      acc$classes[col] <- acc$classes[col] + length(st$q)

      # Log prefix sums of the classes' probability masses.
      n_classes <- length(st$q)
      cum <- numeric(n_classes + 1)
      cum[1] <- -Inf
      for (k in seq_len(n_classes)) {
        cum[k + 1] <- log_add(cum[k],
                              log(st$count[k]) + st$q[k] + log_k)
      }
      st$cum <- cum

      st$state <- layer$state[[id]]
      st$suffix <- suffix_sums(st$state)
      st$sum_lf <- suffix_sums(lf[st$state + 1])
      st$y <- numeric(m)

      if (last_two) {
        two_column_finish(cols[col])
      } else {
        st$up_rest <- suffix_sums(even_split(st$state, n_left))
        st$tail_mass <- lf[st$suffix[1] - cols[col] + 1] -
          sum(lf[cols[(col + 1):n_cols] + 1])
        fill_column(1, cols[col], 0, 0, 0)
      }
    }
    layer <- st$next_layer
  }

  p <- min(acc$p, 1)  # guard against rounding just above 1
  if (!stats) {
    return(p)
  }
  return(list(
    p = p,
    layers = data.frame(
      built = acc$built, reached = acc$reached,
      classes = acc$classes, carried = acc$carried
    )
  ))
}

# dispatch.R
# Entry points named after algorithms; exact_test() and the other
# functions of R/exact_test.R are named after the question. Each function captures the data name for
# the htest object, inspects dim(dat) to route to the rx2, rxc, or
# rxck kernel, and wraps the returned p-value in an htest S3 object.
#
# Internal kernels live in:
#   R/rx2_*.R          pure-R r x 2 implementations (one per algorithm)
#   src/rx2_*.{c,cpp}  compiled r x 2 implementations (one per algorithm)
#   src/rxc_tree_walk.cpp    first-gen r x c kernel (tree entry points)
#   src/rxc_net_tree.cpp    r x c kernel of net_tree_cpp,
#                           net_vander_cpp and net_dp_cpp
#   src/rxck_tree_layers.cpp first-gen r x c x k kernel (shared by all)
#
# First-generation policy: every user-facing dispatcher (tree_memo,
# tree_dp, net_*, etc.) routes rxc and rxck shapes to the same pair
# of compiled kernels. The algorithm-specific rxc/rxck kernels for
# each paradigm (tree_dp, net_vander, net_dp) are second-generation
# work and will replace these fallback calls when written.
#
# tree_memo_profile is the exception: profiling is an rx2-specific
# feature (instrumentation of the memoized tree traversal) and stays
# stubbed for non-rx2 shapes.
#
# Compiled internals are auto-generated into R/RcppExports.R by
# Rcpp::compileAttributes().

# Entries must be counts. Without this the kernels disagree on
# malformed input instead of refusing it: a table containing -1
# returned 0.25 from tree_dp and tree_memo_c, 0 from net_vander_cpp,
# and an error from net_sweep_cpp, so a value that is not a
# contingency table produced three different plausible-looking
# p-values. Fractional entries returned 1 from all four.
.check_counts <- function(dat) {
  if (!is.numeric(dat)) {
    stop('dat must be a numeric or integer table of counts',
         call. = FALSE)
  }
  if (anyNA(dat)) {
    stop('dat must not contain NA or NaN', call. = FALSE)
  }
  if (any(!is.finite(dat))) {
    stop('dat must not contain infinite values', call. = FALSE)
  }
  if (any(dat < 0)) {
    stop('dat must not contain negative counts', call. = FALSE)
  }
  if (any(dat != trunc(dat))) {
    stop('dat must contain whole-number counts', call. = FALSE)
  }
  invisible(dat)
}

.infer_shape <- function(dat) {
  d <- dim(dat)
  if (is.null(d) || !(length(d) %in% c(2L, 3L)))
    stop('dat must be a 2D matrix or 3D array', call. = FALSE)
  if (d[1L] < 2L || d[2L] < 2L)
    stop('dat must have at least 2 rows and 2 columns', call. = FALSE)
  .check_counts(dat)
  if (length(d) == 3L) return('rxck')
  if (d[2L] == 2L) 'rx2' else 'rxc'
}

# net_tree (src/rxc_net_tree.cpp), the r x c kernel of the network
# entry points since 2026-12-18; it takes an integer matrix.
#
# net_tree packs each state into a 64-bit key and refuses tables whose
# state would not fit (many rows with large totals). The first-
# generation tree kernel has no such limit, and these entry points
# answered such tables before net_tree replaced it, so they fall back
# to it for that case only.
.net_tree <- function(dat) {
  x <- as.matrix(dat)
  storage.mode(x) <- 'integer'
  tryCatch(.rxc_net_tree_cpp(x), error = function(e) {
    if (!grepl('64-bit state keys', conditionMessage(e), fixed = TRUE))
      stop(e)
    .rxc_tree_walk_cpp(x)
  })
}

# net_prod (src/rxc_net_prod.cpp) is net_tree computed with products
# instead of logarithms. It is more accurate, but refuses tables whose
# products would underflow and tables with very large totals; those go
# to net_tree. No entry point uses it yet.
.net_prod <- function(dat) {
  x <- as.matrix(dat)
  storage.mode(x) <- 'integer'
  refused <- 'out of range for products|64-bit state keys'
  tryCatch(.rxc_net_prod_cpp(x), error = function(e) {
    if (!grepl(refused, conditionMessage(e))) stop(e)
    .net_tree(x)
  })
}

.not_yet <- function(algo, shape) {
  stop(sprintf("'%s' is not yet implemented for %s tables",
               algo, shape),
       call. = FALSE)
}

# ----- Pure R -----

#' Memoized tree traversal (pure R)
#'
#' @param dat Integer matrix (r x 2 or r x c contingency table) or
#'   3D integer array (r x c x k).
#' @return An htest object matching \code{fisher.test()} output.
#' @export
tree_memo <- function(dat) {
  dname <- deparse(substitute(dat))
  pval <- switch(.infer_shape(dat),
    rx2  = .rx2_tree_memo(dat),
    rxc  = .rxc_tree_walk_cpp(dat),
    rxck = .rxck_tree_layers_cpp(dat)
  )
  make_htest(pval, dname, '[tree_memo]')
}

#' Tree traversal with constrained suffix DP (pure R)
#'
#' @param dat Integer matrix (r x 2 or r x c contingency table) or
#'   3D integer array (r x c x k).
#' @return An htest object matching \code{fisher.test()} output.
#' @importFrom stats dhyper
#' @export
tree_dp <- function(dat) {
  dname <- deparse(substitute(dat))
  pval <- switch(.infer_shape(dat),
    rx2  = .rx2_tree_dp(dat),
    rxc  = .rxc_tree_walk_cpp(dat),
    rxck = .rxck_tree_layers_cpp(dat)
  )
  make_htest(pval, dname, '[tree_dp]')
}

# ----- Compiled C -----

#' Memoized tree traversal (C implementation)
#'
#' @param dat Integer matrix (r x 2 or r x c contingency table) or
#'   3D integer array (r x c x k).
#' @return An htest object matching \code{fisher.test()} output.
#' @export
tree_memo_c <- function(dat) {
  dname <- deparse(substitute(dat))
  pval <- switch(.infer_shape(dat),
    rx2  = .rx2_tree_peak_c(dat),
    rxc  = .rxc_tree_walk_cpp(dat),
    rxck = .rxck_tree_layers_cpp(dat)
  )
  make_htest(pval, dname, '[tree_memo_c]')
}

#' Tree traversal with S4 mode-path dominance (C, no memoization)
#'
#' @param dat Integer matrix (r x 2 or r x c contingency table) or
#'   3D integer array (r x c x k).
#' @return An htest object matching \code{fisher.test()} output.
#' @export
tree_s4_c <- function(dat) {
  dname <- deparse(substitute(dat))
  pval <- switch(.infer_shape(dat),
    rx2  = .rx2_tree_s4_c(dat),
    rxc  = .rxc_tree_walk_cpp(dat),
    rxck = .rxck_tree_layers_cpp(dat)
  )
  make_htest(pval, dname, '[tree_s4_c]')
}

# ----- Compiled C++ -----

#' Memoized tree traversal (C++ implementation)
#'
#' @param dat Integer matrix (r x 2 or r x c contingency table) or
#'   3D integer array (r x c x k).
#' @return An htest object matching \code{fisher.test()} output.
#' @export
tree_memo_cpp <- function(dat) {
  dname <- deparse(substitute(dat))
  pval <- switch(.infer_shape(dat),
    rx2  = .rx2_tree_memo_cpp(dat),
    rxc  = .rxc_tree_walk_cpp(dat),
    rxck = .rxck_tree_layers_cpp(dat)
  )
  make_htest(pval, dname, '[tree_memo_cpp]')
}

#' Tree traversal with constrained suffix DP (C++)
#'
#' @param dat Integer matrix (r x 2 or r x c contingency table) or
#'   3D integer array (r x c x k).
#' @return An htest object matching \code{fisher.test()} output.
#' @export
tree_dp_cpp <- function(dat) {
  dname <- deparse(substitute(dat))
  pval <- switch(.infer_shape(dat),
    rx2  = .rx2_tree_dp_cpp(dat),
    rxc  = .rxc_tree_walk_cpp(dat),
    rxck = .rxck_tree_layers_cpp(dat)
  )
  make_htest(pval, dname, '[tree_dp_cpp]')
}

#' Network enumeration with Vandermonde bulk-sum pruning (C++)
#'
#' @param dat Integer matrix (r x 2 or r x c contingency table) or
#'   3D integer array (r x c x k).
#' @return An htest object matching \code{fisher.test()} output.
#' @export
net_vander_cpp <- function(dat) {
  dname <- deparse(substitute(dat))
  pval <- switch(.infer_shape(dat),
    rx2  = .rx2_net_vander_cpp(dat),
    rxc  = .net_tree(dat),
    rxck = .rxck_tree_layers_cpp(dat)
  )
  make_htest(pval, dname, '[net_vander_cpp]')
}

#' Network enumeration with suffix DP and recurrence (C++)
#'
#' @param dat Integer matrix (r x 2 or r x c contingency table) or
#'   3D integer array (r x c x k).
#' @return An htest object matching \code{fisher.test()} output.
#' @export
net_dp_cpp <- function(dat) {
  dname <- deparse(substitute(dat))
  pval <- switch(.infer_shape(dat),
    rx2  = .rx2_net_dp_cpp(dat),
    rxc  = .net_tree(dat),
    rxck = .rxck_tree_layers_cpp(dat)
  )
  make_htest(pval, dname, '[net_dp_cpp]')
}

#' Network algorithm with two tree steps (C++)
#'
#' Fisher's exact test for an r x c table by the network algorithm of
#' Mehta and Patel, combined with two steps from the tree algorithms:
#' group settlement, which adds whole groups of column fills at once
#' when bounds show that every table below them counts, and an exact
#' finish of the last two columns by a depth-first search under exact
#' bounds. Counts are held in floating point, so the routine has no
#' workspace limit. Each state of the network is packed into a 64-bit
#' key; a table whose state would not fit (many rows with large
#' totals) is passed to the first-generation tree kernel instead. It
#' is the r x c kernel of the other network entry points
#' (\code{net_vander_cpp}, \code{net_dp_cpp}).
#'
#' @param dat Integer matrix (r x 2 or r x c contingency table) or
#'   3D integer array (r x c x k; routed to the first-generation
#'   no-three-way-interaction kernel).
#' @return An htest object matching \code{fisher.test()} output.
#' @export
net_tree_cpp <- function(dat) {
  dname <- deparse(substitute(dat))
  shape <- .infer_shape(dat)
  pval <- if (shape == 'rxck') .rxck_tree_layers_cpp(dat) else .net_tree(dat)
  make_htest(pval, dname, '[net_tree_cpp]')
}

#' Network state-sweep with prefix-class aggregation (C++)
#'
#' Stage-by-stage sweep over (stage, budget) states: paths are
#' aggregated into prefix log-mass classes per state, classified
#' against exact suffix extrema, and whole classes are subtracted
#' or dropped in O(1); at the last two rows each class contributes
#' one prefix-sum difference over shared leaf masses. The
#' Mehta-Patel network algorithm with the Clarkson-Fan-Joe past
#' device, specialized to two columns.
#'
#' @param dat Integer matrix (r x 2 or r x c contingency table) or
#'   3D integer array (r x c x k).
#' @return An htest object matching \code{fisher.test()} output.
#' @export
net_sweep_cpp <- function(dat) {
  dname <- deparse(substitute(dat))
  pval <- switch(.infer_shape(dat),
    rx2  = .rx2_net_sweep_cpp(dat),
    rxc  = .rxc_net_exact_cpp(dat),
    rxck = .rxck_tree_layers_cpp(dat)
  )
  make_htest(pval, dname, '[net_sweep_cpp]')
}

#' Stratified conditional-independence exact test (C++)
#'
#' Exact test that rows are independent of columns given the
#' layer (log-linear \code{[AC][BC]}) in an r x c x k array: the
#' stratified Fisher's exact test. Conditioning on each stratum's
#' margins makes the null law a product of independent r x c
#' hypergeometrics; the kernel convolves per-stratum
#' log-probability distributions with exact suffix extrema and
#' three-case classification. With \code{k = 1} the test reduces
#' to the ordinary r x c Fisher exact test. This is a different
#' hypothesis from the no-three-way-interaction test computed by
#' the \code{rxck} arms of the other dispatchers.
#'
#' @param dat 3D integer array (r x c x k contingency table).
#' @return An htest object.
#' @export
net_ci_cpp <- function(dat) {
  dname <- deparse(substitute(dat))
  if (length(dim(dat)) != 3) {
    stop('net_ci_cpp requires a 3-dimensional array')
  }
  # This entry point routes past .infer_shape(), so it validates the
  # counts itself.
  .check_counts(dat)
  pval <- .rxck_net_strata_cpp(dat)
  make_htest(pval, dname, '[net_ci_cpp]')
}

#' Exact conditional likelihood ratio (G^2) test (C++)
#'
#' Exact test of independence in an r x c table that orders tables by
#' the likelihood ratio statistic
#' \eqn{G^2 = 2 \sum x \log(x / e)}{G^2 = 2 sum x log(x / e)} instead
#' of by their probability. Both margins are fixed, so the reference
#' distribution is the same multivariate hypergeometric as in
#' Fisher's test; the p-value is the probability of the tables whose
#' \eqn{G^2} is at least the observed value. The computation is the
#' network used for Fisher's test in r x c tables (version 5), with
#' \eqn{x \log x}{x log x} in place of \eqn{\log x!}{log x!} as the
#' cell function. It is the test SAS PROC FREQ computes with
#' \code{EXACT LRCHI}.
#'
#' @param dat Integer matrix (r x c contingency table, c >= 2).
#' @return An htest object with the observed \eqn{G^2} as
#'   \code{statistic}.
#' @export
net_g2_cpp <- function(dat) {
  dname <- deparse(substitute(dat))
  if (.infer_shape(dat) == 'rxck') {
    stop('net_g2_cpp requires a 2-dimensional table', call. = FALSE)
  }
  .g2_htest(dat, dname, '[net_g2_cpp]')
}

# Shared by net_g2_cpp() and exact_g2_test().
.g2_htest <- function(dat, dname, label) {
  x <- as.matrix(dat)
  storage.mode(x) <- 'integer'
  pval <- .rxc_net_g2_cpp(x)
  e <- outer(rowSums(x), colSums(x)) / sum(x)
  pos <- x > 0
  g2 <- 2 * sum(x[pos] * log(x[pos] / e[pos]))
  result <- make_htest(pval, dname, label,
    test_name = 'Exact Conditional Likelihood Ratio Test')
  result$statistic <- c(G2 = g2)
  result
}

# tree_memo_profile returns a list with $pvalue and profiling fields.
# The htest gets the profile attached on $profile.

#' Memoized tree traversal with profiling (C++)
#'
#' @param dat Integer matrix (r x 2 contingency table). Profiling is
#'   rx2-specific; r x c and r x c x k shapes are not yet supported.
#' @return An htest object with a \code{$profile} list attached.
#' @export
tree_memo_profile <- function(dat) {
  dname <- deparse(substitute(dat))
  raw <- switch(.infer_shape(dat),
    rx2  = .rx2_tree_memo_profile(dat),
    rxc  = .not_yet('tree_memo_profile', 'r x c'),
    rxck = .not_yet('tree_memo_profile', 'r x c x k')
  )
  result <- make_htest(raw$pvalue, dname, '[tree_memo_profile]')
  result$profile <- raw[setdiff(names(raw), 'pvalue')]
  result
}

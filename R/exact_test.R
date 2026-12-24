# exact_test.R
# Entry points named after the question they answer. The functions in
# R/dispatch.R, named after algorithms, remain for existing code.

.need_2d <- function(dat, fn) {
  if (.infer_shape(dat) == 'rxck') {
    stop(fn, ' requires a 2-dimensional table; for three-way tables ',
         'use exact_strata_test() or exact_interaction_test()',
         call. = FALSE)
  }
  invisible(dat)
}

.need_3d <- function(dat, fn) {
  if (length(dim(dat)) != 3L) {
    stop(fn, ' requires a 3-dimensional array', call. = FALSE)
  }
  .check_counts(dat)
}

# Independence does not depend on which variable is called the row, so
# a 2 x c table is transposed for the kernels that need two columns.
.as_two_columns <- function(dat, method) {
  if (ncol(dat) == 2L) return(dat)
  if (nrow(dat) == 2L) return(t(dat))
  stop("method '", method, "' needs a table with two rows or two ",
       'columns', call. = FALSE)
}

# The faster of two kernels for a two-way table. net_sweep needs two
# columns or two rows. Its time grows with the counts, so with only two
# or three levels of the other variable and a large total net_tree is
# faster (dev/scripts/benchmark_auto_method.R).
.auto_method <- function(dat) {
  few_large <- max(dim(dat)) <= 3L && sum(dat) > 300
  if (min(dim(dat)) == 2L && !few_large) 'net_sweep' else 'net_tree'
}

#' Fisher's exact test of independence in a two-way table
#'
#' Tests whether rows and columns are independent, given both margins.
#' Every method computes the same two-sided p-value as
#' \code{fisher.test()}; they differ in speed and in the sizes they
#' accept.
#'
#' \describe{
#'   \item{\code{'auto'}}{\code{'net_sweep'} for a table with two rows or
#'     two columns, unless the other variable has at most three levels
#'     and the total is above 300. Otherwise \code{'net_tree'}.}
#'   \item{\code{'net_tree'}}{Network algorithm with two tree steps. A
#'     table too large for its state keys goes to \code{'tree_walk'}.}
#'   \item{\code{'net_sweep'}}{Network that sweeps row by row. Needs
#'     two rows or two columns.}
#'   \item{\code{'tree_scan'}}{Short tree search with exact bounds, row
#'     by row. Needs two rows or two columns. Fast on small tables; its
#'     time grows quickly with the number of levels.}
#'   \item{\code{'tree_peak'}}{Tree search outward from the most
#'     probable value. Needs two rows or two columns, and at most 20
#'     levels of the other variable.}
#'   \item{\code{'tree_walk'}}{Tree search cell by cell.}
#'   \item{\code{'tree_twocol'}}{Tree search that solves the last
#'     two-column part exactly.}
#' }
#'
#' @param dat Matrix of counts with at least two rows and two columns.
#' @param method The algorithm to use; see Details.
#' @return An htest object matching \code{fisher.test()} output.
#' @seealso \code{\link{exact_g2_test}},
#'   \code{\link{exact_strata_test}},
#'   \code{\link{exact_interaction_test}}
#' @examples
#' x <- matrix(c(3, 1, 2, 0, 4, 2, 1, 1, 5), 3)
#' exact_test(x)
#' exact_test(x, method = 'tree_twocol')
#' @export
exact_test <- function(dat, method = c('auto', 'net_tree', 'net_sweep',
                                       'tree_scan', 'tree_peak',
                                       'tree_walk', 'tree_twocol')) {
  dname <- deparse1(substitute(dat))
  method <- match.arg(method)
  .need_2d(dat, 'exact_test()')
  if (method == 'auto') method <- .auto_method(dat)
  pval <- switch(method,
    net_tree    = .net_tree(dat),
    net_sweep   = .rx2_net_sweep_cpp(.as_two_columns(dat, method)),
    tree_scan   = .rx2_tree_scan_cpp(.as_two_columns(dat, method)),
    tree_peak   = .rx2_tree_peak_c(.as_two_columns(dat, method)),
    tree_walk   = .rxc_tree_walk_cpp(dat),
    tree_twocol = .rxc_tree_twocol_cpp(dat)
  )
  make_htest(pval, dname, paste0('[', method, ']'))
}

#' Exact likelihood ratio (G^2) test of independence
#'
#' Tests independence of rows and columns, given both margins, with
#' tables ordered by the likelihood ratio statistic \eqn{G^2} instead
#' of by their probability. It is the same computation as
#' \code{\link{net_g2_cpp}}.
#'
#' @inheritParams exact_test
#' @return An htest object with the observed \eqn{G^2} as
#'   \code{statistic}.
#' @examples
#' exact_g2_test(matrix(c(3, 1, 2, 0, 4, 2, 1, 1, 5), 3))
#' @export
exact_g2_test <- function(dat) {
  dname <- deparse1(substitute(dat))
  .need_2d(dat, 'exact_g2_test()')
  .g2_htest(dat, dname, '[net_g2]')
}

#' Exact test of independence within every stratum
#'
#' Tests whether rows and columns are independent within every layer
#' of a three-way table. It is the same computation as
#' \code{\link{net_ci_cpp}}.
#'
#' @param dat Three-dimensional array of counts: rows, columns, strata.
#' @return An htest object.
#' @examples
#' exact_strata_test(array(c(3, 1, 2, 4, 2, 2, 1, 5), c(2, 2, 2)))
#' @export
exact_strata_test <- function(dat) {
  dname <- deparse1(substitute(dat))
  .need_3d(dat, 'exact_strata_test()')
  make_htest(.rxck_net_strata_cpp(dat), dname, '[net_strata]',
    test_name = 'Exact Test of Conditional Independence')
}

#' Exact test of no three-way interaction
#'
#' Tests whether the association between rows and columns is the same
#' in every layer of a three-way table, given all two-way margins.
#'
#' @inheritParams exact_strata_test
#' @return An htest object.
#' @examples
#' exact_interaction_test(array(c(3, 1, 2, 4, 2, 2, 1, 5), c(2, 2, 2)))
#' @export
exact_interaction_test <- function(dat) {
  dname <- deparse1(substitute(dat))
  .need_3d(dat, 'exact_interaction_test()')
  .infer_shape(dat)
  make_htest(.rxck_tree_layers_cpp(dat), dname, '[tree_layers]',
    test_name = 'Exact Test of No Three-Way Interaction')
}

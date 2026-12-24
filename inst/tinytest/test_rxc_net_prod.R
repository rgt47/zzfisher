library(tinytest)

# net_prod (src/rxc_net_prod.cpp) and its fallback .net_prod(), against
# p-values computed in integer arithmetic (tools/make-exact-rxc.py) and
# against net_tree.

ns <- asNamespace('zzfisher')
prod_p <- get('.rxc_net_prod_cpp', envir = ns)
safe_p <- get('.net_prod', envir = ns)
tree_p <- get('.net_tree', envir = ns)
int <- function(...) {
  x <- rbind(...)
  storage.mode(x) <- 'integer'
  x
}
rel <- function(a, b) abs(a / b - 1)

ref <- read.table('exact_rxc.txt', col.names = c('type', 'm', 'c', 'p', 'x'),
                  colClasses = c('character', 'integer', 'integer',
                                 'numeric', 'character'))
expect_equal(nrow(ref), 493L)
tabs <- Map(function(x, m, c) {
  matrix(as.integer(strsplit(x, ',')[[1]]), m, c, byrow = TRUE)
}, ref$x, ref$m, ref$c)
err <- function(f) rel(vapply(tabs, f, 0), ref$p)
expect_true(max(err(prod_p)) < 2e-14, info = 'net_prod against exact values')
expect_true(max(err(tree_p)) < 5e-12, info = 'net_tree against exact values')
expect_true(max(err(function(x) prod_p(t(x)[, nrow(x):1]))) < 2e-14,
  info = 'transposing and reordering do not change the p-value')

# Ranges the reference file does not reach: equal margins, many rows,
# two rows with many columns, one dominant cell, larger totals.
set.seed(17)
random_table <- function(m, c, n) {
  repeat {
    x <- matrix(rmultinom(1, n, outer(rexp(m) + .3, rexp(c) + .3)), m)
    if (all(rowSums(x) > 0) && all(colSums(x) > 0)) return(x)
  }
}
more <- c(
  replicate(10, random_table(3, 3, 500), simplify = FALSE),
  replicate(10, random_table(2, 12, 60), simplify = FALSE),
  replicate(10, random_table(8, 3, 30), simplify = FALSE),
  replicate(10, random_table(4, 4, 80), simplify = FALSE),
  list(int(c(3000, 7, 1), c(3, 2, 4), c(5, 1, 6)),
       int(c(4, 0, 0, 0), c(0, 4, 0, 0), c(0, 0, 4, 0), c(0, 0, 0, 4)),
       int(rep(1, 6), rep(1, 6), rep(1, 6)),
       int(c(5, 1), c(0, 6)), int(c(1, 0), c(0, 1)))
)
for (x in more) {
  expect_true(rel(prod_p(x), tree_p(x)) < 1e-10,
    info = paste('net_prod agrees with net_tree on', deparse1(x)))
}

expect_identical(prod_p(int(c(0, 0, 0), c(1, 2, 3))), 1)
expect_true(rel(prod_p(int(c(3, 1, 0), c(0, 0, 0), c(0, 2, 5))),
  fisher.test(int(c(3, 1, 0), c(0, 2, 5)))$p.value) < 1e-9,
  info = 'an empty row changes nothing')
expect_error(prod_p(int(c(-1, 2), c(3, 4))), 'non-negative')
expect_error(prod_p(int(c(NA, 2), c(3, 4))), 'NA')

# Fallback
tiny <- diag(200L, 3)
expect_error(prod_p(tiny), 'out of range for products')
expect_identical(safe_p(tiny), tree_p(tiny),
  info = 'products would underflow: net_tree answers')
big <- int(c(20000, 19800), c(20100, 20050))
expect_error(prod_p(big), 'out of range for products')
expect_identical(safe_p(big), tree_p(big),
  info = 'large total: net_tree answers')
wide <- matrix(1L, 40, 40)
wide[1, 1] <- 5L
expect_error(prod_p(wide), '64-bit state keys')
expect_identical(safe_p(tabs[[1]]), prod_p(tabs[[1]]))
expect_error(safe_p(int(c(-1, 2), c(3, 4))), 'non-negative',
  info = 'other errors are passed on')

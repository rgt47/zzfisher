library(tinytest)

# The entry points named after questions. Each must agree with an
# independent reference where there is one, and with the older entry
# point that runs the same kernel.

rel <- function(a, b) abs(a - b) / b
methods <- c('auto', 'net_tree', 'net_sweep', 'tree_peak', 'tree_walk',
             'tree_twocol')
two_col <- c('net_sweep', 'tree_peak')

tabs <- list(
  tall = cbind(c(3, 0, 5, 2, 4), c(1, 6, 2, 2, 0)),
  square = matrix(c(1, 9, 11, 3), 2),
  general = matrix(c(3, 1, 2, 0, 4, 2, 1, 1, 5), 3),
  oblong = rbind(c(4, 0, 1, 2), c(1, 3, 2, 0), c(0, 2, 5, 1))
)
tabs$wide <- t(tabs$tall)
for (nm in names(tabs)) {
  x <- tabs[[nm]]
  want <- fisher.test(x)$p.value
  for (m in methods) {
    if (m %in% two_col && min(dim(x)) > 2) {
      expect_error(exact_test(x, method = m), 'two rows or two columns',
        info = paste(m, 'refuses', nm))
    } else {
      expect_true(rel(exact_test(x, method = m)$p.value, want) < 1e-9,
        info = paste(m, 'matches fisher.test on', nm))
    }
  }
}

res <- exact_test(tabs$general)
expect_inherits(res, 'htest')
expect_identical(res$data.name, 'tabs$general')
expect_true(grepl('[net_tree]', res$method, fixed = TRUE),
  info = 'auto reports the algorithm it ran')
expect_error(exact_test(tabs$general, method = 'no_such'))
expect_error(exact_test(matrix(c(-1, 2, 3, 4), 2)), 'negative')

g2 <- exact_g2_test(tabs$general)
old <- net_g2_cpp(tabs$general)
expect_identical(g2$p.value, old$p.value)
expect_identical(g2$statistic, old$statistic)

a <- array(c(3, 1, 2, 4, 2, 2, 1, 5), c(2, 2, 2))
expect_identical(exact_strata_test(a)$p.value, net_ci_cpp(a)$p.value)
expect_identical(exact_interaction_test(a)$p.value,
  net_tree_cpp(a)$p.value)
one <- array(tabs$general, c(3, 3, 1))
expect_true(rel(exact_strata_test(one)$p.value,
  fisher.test(tabs$general)$p.value) < 1e-9,
  info = 'one stratum is the ordinary test')

expect_error(exact_test(a), 'exact_strata_test')
expect_error(exact_g2_test(a), '2-dimensional')
expect_error(exact_strata_test(tabs$general), '3-dimensional')
expect_error(exact_interaction_test(tabs$general), '3-dimensional')
expect_error(exact_strata_test(-a), 'negative')

# Unit tests for rx2.R
# Compares results to R's built-in fisher.test() which implements Joe's algorithm

source("rx2.R")

# Test framework helper
test_that <- function(description, code) {
  tryCatch({
    result <- eval(code)
    if (isTRUE(result)) {
      cat(paste0("[PASS] ", description, "\n"))
      return(TRUE)
    } else {
      cat(paste0("[FAIL] ", description, "\n"))
      return(FALSE)
    }
  }, error = function(e) {
    cat(paste0("[ERROR] ", description, ": ", e$message, "\n"))
    return(FALSE)
  })
}

expect_equal <- function(actual, expected, tolerance = 1e-6) {
  abs(actual - expected) < tolerance
}

# Track test results
results <- list(passed = 0, failed = 0, errors = 0)

run_test <- function(description, code) {
  result <- test_that(description, code)
  if (isTRUE(result)) {
    results$passed <<- results$passed + 1
  } else {
    results$failed <<- results$failed + 1
  }
}

cat("\n========================================\n")
cat("Unit Tests for rx2.R (Fisher's Exact Test)\n")
cat("========================================\n\n")

# ------------------------------------------------------------------------------
# Test 1: Example from rx2.R - first table
# ------------------------------------------------------------------------------
run_test("Example 1 from rx2.R (4x2 table)", {
  dat <- structure(c(2L, 0L, 1L, 2L, 0L, 1L, 2L, 1L), .Dim = c(4L, 2L))
  rx2_pval <- rx2(dat)
  fisher_pval <- fisher.test(dat)$p.value
  cat(sprintf("  rx2: %.10f, fisher.test: %.10f\n", rx2_pval, fisher_pval))
  expect_equal(rx2_pval, fisher_pval)
})

# ------------------------------------------------------------------------------
# Test 2: Example from rx2.R - second table
# ------------------------------------------------------------------------------
run_test("Example 2 from rx2.R (4x2 table with zeros)", {
  dat <- structure(c(0, 1, 3, 0, 2, 0, 1, 1), .Dim = c(4L, 2L))
  rx2_pval <- rx2(dat)
  fisher_pval <- fisher.test(dat)$p.value
  cat(sprintf("  rx2: %.10f, fisher.test: %.10f\n", rx2_pval, fisher_pval))
  expect_equal(rx2_pval, fisher_pval)
})

# ------------------------------------------------------------------------------
# Test 3: Classic 2x2 table (Lady tasting tea)
# ------------------------------------------------------------------------------
run_test("Classic 2x2 table", {
  dat <- matrix(c(3, 1, 1, 3), nrow = 2)
  rx2_pval <- rx2(dat)
  fisher_pval <- fisher.test(dat)$p.value
  cat(sprintf("  rx2: %.10f, fisher.test: %.10f\n", rx2_pval, fisher_pval))
  expect_equal(rx2_pval, fisher_pval)
})

# ------------------------------------------------------------------------------
# Test 4: 2x2 table with perfect association
# ------------------------------------------------------------------------------
run_test("2x2 table with perfect association", {
  dat <- matrix(c(5, 0, 0, 5), nrow = 2)
  rx2_pval <- rx2(dat)
  fisher_pval <- fisher.test(dat)$p.value
  cat(sprintf("  rx2: %.10f, fisher.test: %.10f\n", rx2_pval, fisher_pval))
  expect_equal(rx2_pval, fisher_pval)
})

# ------------------------------------------------------------------------------
# Test 5: 2x2 table with no association (balanced)
# ------------------------------------------------------------------------------
run_test("2x2 table with no association", {
  dat <- matrix(c(5, 5, 5, 5), nrow = 2)
  rx2_pval <- rx2(dat)
  fisher_pval <- fisher.test(dat)$p.value
  cat(sprintf("  rx2: %.10f, fisher.test: %.10f\n", rx2_pval, fisher_pval))
  expect_equal(rx2_pval, fisher_pval)
})

# ------------------------------------------------------------------------------
# Test 6: 3x2 table
# ------------------------------------------------------------------------------
run_test("3x2 table", {
  dat <- matrix(c(1, 2, 3, 4, 5, 6), nrow = 3)
  rx2_pval <- rx2(dat)
  fisher_pval <- fisher.test(dat)$p.value
  cat(sprintf("  rx2: %.10f, fisher.test: %.10f\n", rx2_pval, fisher_pval))
  expect_equal(rx2_pval, fisher_pval)
})

# ------------------------------------------------------------------------------
# Test 7: 5x2 table
# ------------------------------------------------------------------------------
run_test("5x2 table", {
  dat <- matrix(c(2, 1, 3, 0, 4, 1, 2, 0, 3, 1), nrow = 5)
  rx2_pval <- rx2(dat)
  fisher_pval <- fisher.test(dat)$p.value
  cat(sprintf("  rx2: %.10f, fisher.test: %.10f\n", rx2_pval, fisher_pval))
  expect_equal(rx2_pval, fisher_pval)
})

# ------------------------------------------------------------------------------
# Test 8: 3x2 table with zeros
# ------------------------------------------------------------------------------
run_test("3x2 table with zeros", {
  dat <- matrix(c(0, 3, 2, 4, 0, 1), nrow = 3)
  rx2_pval <- rx2(dat)
  fisher_pval <- fisher.test(dat)$p.value
  cat(sprintf("  rx2: %.10f, fisher.test: %.10f\n", rx2_pval, fisher_pval))
  expect_equal(rx2_pval, fisher_pval)
})

# ------------------------------------------------------------------------------
# Test 9: Larger 6x2 table
# ------------------------------------------------------------------------------
run_test("6x2 table", {
  dat <- matrix(c(1, 2, 0, 3, 1, 2, 2, 1, 3, 0, 2, 1), nrow = 6)
  rx2_pval <- rx2(dat)
  fisher_pval <- fisher.test(dat)$p.value
  cat(sprintf("  rx2: %.10f, fisher.test: %.10f\n", rx2_pval, fisher_pval))
  expect_equal(rx2_pval, fisher_pval)
})

# ------------------------------------------------------------------------------
# Test 10: 2x2 table with small counts
# ------------------------------------------------------------------------------
run_test("2x2 table with small counts", {
  dat <- matrix(c(1, 0, 0, 1), nrow = 2)
  rx2_pval <- rx2(dat)
  fisher_pval <- fisher.test(dat)$p.value
  cat(sprintf("  rx2: %.10f, fisher.test: %.10f\n", rx2_pval, fisher_pval))
  expect_equal(rx2_pval, fisher_pval)
})

# ------------------------------------------------------------------------------
# Test 11: 4x2 table from medical study scenario
# ------------------------------------------------------------------------------
run_test("4x2 medical study table", {
  dat <- matrix(c(8, 4, 2, 1, 2, 6, 8, 9), nrow = 4)
  rx2_pval <- rx2(dat)
  fisher_pval <- fisher.test(dat)$p.value
  cat(sprintf("  rx2: %.10f, fisher.test: %.10f\n", rx2_pval, fisher_pval))
  expect_equal(rx2_pval, fisher_pval)
})

# ------------------------------------------------------------------------------
# Test 12: 3x2 table with one row all zeros in one column
# ------------------------------------------------------------------------------
run_test("3x2 table with sparse row", {
  dat <- matrix(c(5, 0, 3, 0, 4, 2), nrow = 3)
  rx2_pval <- rx2(dat)
  fisher_pval <- fisher.test(dat)$p.value
  cat(sprintf("  rx2: %.10f, fisher.test: %.10f\n", rx2_pval, fisher_pval))
  expect_equal(rx2_pval, fisher_pval)
})

# ------------------------------------------------------------------------------
# Test 13: Highly significant table
# ------------------------------------------------------------------------------
run_test("Highly significant 3x2 table", {
  dat <- matrix(c(10, 0, 0, 0, 0, 10), nrow = 3)
  rx2_pval <- rx2(dat)
  fisher_pval <- fisher.test(dat)$p.value
  cat(sprintf("  rx2: %.10f, fisher.test: %.10f\n", rx2_pval, fisher_pval))
  expect_equal(rx2_pval, fisher_pval)
})

# ------------------------------------------------------------------------------
# Test 14: Non-significant table
# ------------------------------------------------------------------------------
run_test("Non-significant 4x2 table", {
  dat <- matrix(c(3, 3, 3, 3, 3, 3, 3, 3), nrow = 4)
  rx2_pval <- rx2(dat)
  fisher_pval <- fisher.test(dat)$p.value
  cat(sprintf("  rx2: %.10f, fisher.test: %.10f\n", rx2_pval, fisher_pval))
  expect_equal(rx2_pval, fisher_pval)
})

# ------------------------------------------------------------------------------
# Test 15: Asymmetric counts
# ------------------------------------------------------------------------------
run_test("Asymmetric 3x2 table", {
  dat <- matrix(c(1, 10, 1, 9, 2, 2), nrow = 3)
  rx2_pval <- rx2(dat)
  fisher_pval <- fisher.test(dat)$p.value
  cat(sprintf("  rx2: %.10f, fisher.test: %.10f\n", rx2_pval, fisher_pval))
  expect_equal(rx2_pval, fisher_pval)
})

# ------------------------------------------------------------------------------
# Test 16: Random 4x2 table set 1
# ------------------------------------------------------------------------------
run_test("Random 4x2 table (set 1)", {
  set.seed(123)
  dat <- matrix(sample(0:5, 8, replace = TRUE), nrow = 4)
  rx2_pval <- rx2(dat)
  fisher_pval <- fisher.test(dat)$p.value
  cat(sprintf("  Table: %s\n", paste(dat, collapse = ", ")))
  cat(sprintf("  rx2: %.10f, fisher.test: %.10f\n", rx2_pval, fisher_pval))
  expect_equal(rx2_pval, fisher_pval)
})

# ------------------------------------------------------------------------------
# Test 17: Random 5x2 table set 1
# ------------------------------------------------------------------------------
run_test("Random 5x2 table (set 1)", {
  set.seed(456)
  dat <- matrix(sample(0:4, 10, replace = TRUE), nrow = 5)
  rx2_pval <- rx2(dat)
  fisher_pval <- fisher.test(dat)$p.value
  cat(sprintf("  Table: %s\n", paste(dat, collapse = ", ")))
  cat(sprintf("  rx2: %.10f, fisher.test: %.10f\n", rx2_pval, fisher_pval))
  expect_equal(rx2_pval, fisher_pval)
})

# ------------------------------------------------------------------------------
# Test 18: Random 3x2 table set 1
# ------------------------------------------------------------------------------
run_test("Random 3x2 table (set 1)", {
  set.seed(789)
  dat <- matrix(sample(0:6, 6, replace = TRUE), nrow = 3)
  rx2_pval <- rx2(dat)
  fisher_pval <- fisher.test(dat)$p.value
  cat(sprintf("  Table: %s\n", paste(dat, collapse = ", ")))
  cat(sprintf("  rx2: %.10f, fisher.test: %.10f\n", rx2_pval, fisher_pval))
  expect_equal(rx2_pval, fisher_pval)
})

# ------------------------------------------------------------------------------
# Test 19: Edge case - single row with variation
# ------------------------------------------------------------------------------
run_test("2x2 minimal table", {
  dat <- matrix(c(1, 1, 1, 1), nrow = 2)
  rx2_pval <- rx2(dat)
  fisher_pval <- fisher.test(dat)$p.value
  cat(sprintf("  rx2: %.10f, fisher.test: %.10f\n", rx2_pval, fisher_pval))
  expect_equal(rx2_pval, fisher_pval)
})

# ------------------------------------------------------------------------------
# Test 20: Larger counts
# ------------------------------------------------------------------------------
run_test("3x2 table with larger counts", {
  dat <- matrix(c(15, 8, 12, 5, 12, 18), nrow = 3)
  rx2_pval <- rx2(dat)
  fisher_pval <- fisher.test(dat)$p.value
  cat(sprintf("  rx2: %.10f, fisher.test: %.10f\n", rx2_pval, fisher_pval))
  expect_equal(rx2_pval, fisher_pval)
})

# ------------------------------------------------------------------------------
# Summary
# ------------------------------------------------------------------------------
cat("\n========================================\n")
cat("Test Summary\n")
cat("========================================\n")
cat(sprintf("Passed: %d\n", results$passed))
cat(sprintf("Failed: %d\n", results$failed))
cat(sprintf("Total:  %d\n", results$passed + results$failed))
cat("========================================\n")

if (results$failed == 0) {
  cat("\nAll tests passed! rx2() matches fisher.test() results.\n")
} else {
  cat(sprintf("\n%d test(s) failed. Please review the output above.\n", results$failed))
}

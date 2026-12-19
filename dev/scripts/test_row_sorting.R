#' Test whether sorting rows by decreasing R_i improves pruning efficiency
#'
#' Compares rx2_elegant (no sorting) vs rx2_sorted (with row sorting)

source("rx2_elegant.R")

rx2_sorted <- function(dat) {
  r <- nrow(dat)
  R_orig <- rowSums(dat)

  # Sort rows by decreasing row totals
  ord <- order(R_orig, decreasing = TRUE)
  dat <- dat[ord, , drop = FALSE]

  R <- rowSums(dat)
  C <- colSums(dat)
  N <- sum(R)

  lg_cache <- lgamma(seq_len(N + 2))
  lg <- function(x) lg_cache[x + 1L]

  cns <- sum(lg(R)) + sum(lg(C)) - lg(N)

  calc_prob <- function(y) {
    exp(cns - sum(lg(y)) - sum(lg(R - y)))
  }

  obs <- calc_prob(dat[, 1])
  tol <- obs * 64 * .Machine$double.eps

  max_prob <- function(rows, A, N_sub, y) {
    nr <- length(rows)
    if (nr == 0L) return(calc_prob(y))
    if (nr == 1L) {
      y[rows] <- A
      return(calc_prob(y))
    }

    R_sub <- R[rows]

    if (A == 0L) {
      y[rows] <- 0L
      return(calc_prob(y))
    }
    if (A == N_sub) {
      y[rows] <- R_sub
      return(calc_prob(y))
    }

    mu <- R_sub * A / N_sub
    lo <- as.integer(pmax(0L, floor(mu)))
    hi <- as.integer(pmin(R_sub, ceiling(mu)))

    best_p <- 0

    if (nr == 2L) {
      for (v1 in lo[1]:hi[1]) {
        v2 <- A - v1
        if (v2 >= lo[2] && v2 <= hi[2]) {
          y[rows[1]] <- v1
          y[rows[2]] <- v2
          p <- calc_prob(y)
          if (p > best_p) best_p <- p
        }
      }
    } else {
      search_max <- function(idx, rem, partial) {
        if (idx > nr) {
          if (rem == 0L) {
            y[rows] <- partial
            return(calc_prob(y))
          }
          return(0)
        }
        best <- 0
        v_lo <- lo[idx]
        v_hi <- min(hi[idx], rem)
        if (v_lo > v_hi) return(0)
        for (v in v_lo:v_hi) {
          p <- search_max(idx + 1L, rem - v, c(partial, v))
          if (p > best) best <- p
        }
        best
      }
      best_p <- search_max(1L, A, integer(0))
    }

    best_p
  }

  min_prob <- function(rows, A, N_sub, y) {
    nr <- length(rows)
    if (nr == 0L) return(calc_prob(y))
    if (nr == 1L) {
      y[rows] <- A
      return(calc_prob(y))
    }

    R_sub <- R[rows]

    if (A == 0L) {
      y[rows] <- 0L
      return(calc_prob(y))
    }
    if (A == N_sub) {
      y[rows] <- R_sub
      return(calc_prob(y))
    }

    best_p <- Inf

    for (mask in 0L:(2L^nr - 1L)) {
      corner_sum <- 0L
      for (i in seq_len(nr)) {
        if (bitwAnd(mask, 2L^(i - 1L)) > 0L) {
          corner_sum <- corner_sum + R_sub[i]
        }
      }

      if (corner_sum == A) {
        y_trial <- integer(nr)
        for (i in seq_len(nr)) {
          if (bitwAnd(mask, 2L^(i - 1L)) > 0L) {
            y_trial[i] <- R_sub[i]
          }
        }
        y[rows] <- y_trial
        p <- calc_prob(y)
        if (p < best_p) best_p <- p
      }

      for (k in seq_len(nr)) {
        k_contributes <- bitwAnd(mask, 2L^(k - 1L)) > 0L
        base_sum <- corner_sum - if (k_contributes) R_sub[k] else 0L
        slack_val <- A - base_sum

        if (slack_val >= 0L && slack_val <= R_sub[k]) {
          y_trial <- integer(nr)
          for (i in seq_len(nr)) {
            if (i == k) {
              y_trial[i] <- slack_val
            } else if (bitwAnd(mask, 2L^(i - 1L)) > 0L) {
              y_trial[i] <- R_sub[i]
            }
          }
          y[rows] <- y_trial
          p <- calc_prob(y)
          if (p < best_p) best_p <- p
        }
      }
    }

    best_p
  }

  pv <- 1
  node_count <- 0L

  trv <- function(k, dec, x, C_rem, y, ppp, N_rem, xc, inc) {
    node_count <<- node_count + 1L

    if (k == r) {
      y[r] <- C_rem
      p <- calc_prob(y)
      if (p - obs > tol) pv <<- pv - p
      return(invisible(NULL))
    }

    C0 <- C_rem
    y0 <- y
    N0 <- N_rem
    ppp0 <- ppp

    xlo <- max(0L, C_rem - sum(R[(k + 1):r]))
    xup <- min(R[k], C_rem)

    if (dec) {
      mu_k <- R[k] * C_rem / N_rem
      xc <- as.integer(max(xlo, min(xup, round(mu_k))))
      x <- xc
    }

    if (x < xlo) return(invisible(NULL))

    if (x > xup) {
      trv(k, FALSE, xc - 1L, C0, y0, ppp0, N0, xc, -1L)
      return(invisible(NULL))
    }

    y[k] <- x
    pp <- dhyper(x, C_rem, N_rem - C_rem, R[k])
    ppp <- ppp * pp
    C_rem <- C_rem - x
    N_rem <- sum(R[(k + 1):r])

    if (r - k > 1L) {
      rows_remain <- (k + 1):r
      mxp <- max_prob(rows_remain, C_rem, N_rem, y)
      mnp <- min_prob(rows_remain, C_rem, N_rem, y)

      if (mnp - obs > tol) {
        pv <<- pv - ppp
        trv(k, FALSE, x + inc, C0, y0, ppp0, N0, xc, inc)
        return(invisible(NULL))
      }

      if (mxp - obs <= tol) {
        trv(k, FALSE, x + inc, C0, y0, ppp0, N0, xc, inc)
        return(invisible(NULL))
      }
    }

    trv(k + 1, TRUE, 0L, C_rem, y, ppp, N_rem, 0L, 1L)
    trv(k, FALSE, x + inc, C0, y0, ppp0, N0, xc, inc)

    invisible(NULL)
  }

  mu_1 <- R[1] * C[1] / N
  xlo <- max(0L, C[1] - sum(R[2:r]))
  xup <- min(R[1], C[1])
  x0 <- as.integer(max(xlo, min(xup, round(mu_1))))

  trv(1, TRUE, x0, C[1], dat[, 1], 1, N, 0L, 1L)

  list(pvalue = pv, nodes = node_count)
}

rx2_unsorted <- function(dat) {
  r <- nrow(dat)
  R <- rowSums(dat)
  C <- colSums(dat)
  N <- sum(R)

  lg_cache <- lgamma(seq_len(N + 2))
  lg <- function(x) lg_cache[x + 1L]

  cns <- sum(lg(R)) + sum(lg(C)) - lg(N)

  calc_prob <- function(y) {
    exp(cns - sum(lg(y)) - sum(lg(R - y)))
  }

  obs <- calc_prob(dat[, 1])
  tol <- obs * 64 * .Machine$double.eps

  max_prob <- function(rows, A, N_sub, y) {
    nr <- length(rows)
    if (nr == 0L) return(calc_prob(y))
    if (nr == 1L) {
      y[rows] <- A
      return(calc_prob(y))
    }

    R_sub <- R[rows]

    if (A == 0L) {
      y[rows] <- 0L
      return(calc_prob(y))
    }
    if (A == N_sub) {
      y[rows] <- R_sub
      return(calc_prob(y))
    }

    mu <- R_sub * A / N_sub
    lo <- as.integer(pmax(0L, floor(mu)))
    hi <- as.integer(pmin(R_sub, ceiling(mu)))

    best_p <- 0

    if (nr == 2L) {
      for (v1 in lo[1]:hi[1]) {
        v2 <- A - v1
        if (v2 >= lo[2] && v2 <= hi[2]) {
          y[rows[1]] <- v1
          y[rows[2]] <- v2
          p <- calc_prob(y)
          if (p > best_p) best_p <- p
        }
      }
    } else {
      search_max <- function(idx, rem, partial) {
        if (idx > nr) {
          if (rem == 0L) {
            y[rows] <- partial
            return(calc_prob(y))
          }
          return(0)
        }
        best <- 0
        v_lo <- lo[idx]
        v_hi <- min(hi[idx], rem)
        if (v_lo > v_hi) return(0)
        for (v in v_lo:v_hi) {
          p <- search_max(idx + 1L, rem - v, c(partial, v))
          if (p > best) best <- p
        }
        best
      }
      best_p <- search_max(1L, A, integer(0))
    }

    best_p
  }

  min_prob <- function(rows, A, N_sub, y) {
    nr <- length(rows)
    if (nr == 0L) return(calc_prob(y))
    if (nr == 1L) {
      y[rows] <- A
      return(calc_prob(y))
    }

    R_sub <- R[rows]

    if (A == 0L) {
      y[rows] <- 0L
      return(calc_prob(y))
    }
    if (A == N_sub) {
      y[rows] <- R_sub
      return(calc_prob(y))
    }

    best_p <- Inf

    for (mask in 0L:(2L^nr - 1L)) {
      corner_sum <- 0L
      for (i in seq_len(nr)) {
        if (bitwAnd(mask, 2L^(i - 1L)) > 0L) {
          corner_sum <- corner_sum + R_sub[i]
        }
      }

      if (corner_sum == A) {
        y_trial <- integer(nr)
        for (i in seq_len(nr)) {
          if (bitwAnd(mask, 2L^(i - 1L)) > 0L) {
            y_trial[i] <- R_sub[i]
          }
        }
        y[rows] <- y_trial
        p <- calc_prob(y)
        if (p < best_p) best_p <- p
      }

      for (k in seq_len(nr)) {
        k_contributes <- bitwAnd(mask, 2L^(k - 1L)) > 0L
        base_sum <- corner_sum - if (k_contributes) R_sub[k] else 0L
        slack_val <- A - base_sum

        if (slack_val >= 0L && slack_val <= R_sub[k]) {
          y_trial <- integer(nr)
          for (i in seq_len(nr)) {
            if (i == k) {
              y_trial[i] <- slack_val
            } else if (bitwAnd(mask, 2L^(i - 1L)) > 0L) {
              y_trial[i] <- R_sub[i]
            }
          }
          y[rows] <- y_trial
          p <- calc_prob(y)
          if (p < best_p) best_p <- p
        }
      }
    }

    best_p
  }

  pv <- 1
  node_count <- 0L

  trv <- function(k, dec, x, C_rem, y, ppp, N_rem, xc, inc) {
    node_count <<- node_count + 1L

    if (k == r) {
      y[r] <- C_rem
      p <- calc_prob(y)
      if (p - obs > tol) pv <<- pv - p
      return(invisible(NULL))
    }

    C0 <- C_rem
    y0 <- y
    N0 <- N_rem
    ppp0 <- ppp

    xlo <- max(0L, C_rem - sum(R[(k + 1):r]))
    xup <- min(R[k], C_rem)

    if (dec) {
      mu_k <- R[k] * C_rem / N_rem
      xc <- as.integer(max(xlo, min(xup, round(mu_k))))
      x <- xc
    }

    if (x < xlo) return(invisible(NULL))

    if (x > xup) {
      trv(k, FALSE, xc - 1L, C0, y0, ppp0, N0, xc, -1L)
      return(invisible(NULL))
    }

    y[k] <- x
    pp <- dhyper(x, C_rem, N_rem - C_rem, R[k])
    ppp <- ppp * pp
    C_rem <- C_rem - x
    N_rem <- sum(R[(k + 1):r])

    if (r - k > 1L) {
      rows_remain <- (k + 1):r
      mxp <- max_prob(rows_remain, C_rem, N_rem, y)
      mnp <- min_prob(rows_remain, C_rem, N_rem, y)

      if (mnp - obs > tol) {
        pv <<- pv - ppp
        trv(k, FALSE, x + inc, C0, y0, ppp0, N0, xc, inc)
        return(invisible(NULL))
      }

      if (mxp - obs <= tol) {
        trv(k, FALSE, x + inc, C0, y0, ppp0, N0, xc, inc)
        return(invisible(NULL))
      }
    }

    trv(k + 1, TRUE, 0L, C_rem, y, ppp, N_rem, 0L, 1L)
    trv(k, FALSE, x + inc, C0, y0, ppp0, N0, xc, inc)

    invisible(NULL)
  }

  mu_1 <- R[1] * C[1] / N
  xlo <- max(0L, C[1] - sum(R[2:r]))
  xup <- min(R[1], C[1])
  x0 <- as.integer(max(xlo, min(xup, round(mu_1))))

  trv(1, TRUE, x0, C[1], dat[, 1], 1, N, 0L, 1L)

  list(pvalue = pv, nodes = node_count)
}

# Run comparison tests
set.seed(42)
n_tests <- 100

results <- data.frame(
  test = integer(n_tests),
  r = integer(n_tests),
  N = integer(n_tests),
  nodes_unsorted = integer(n_tests),
  nodes_sorted = integer(n_tests),
  time_unsorted = numeric(n_tests),
  time_sorted = numeric(n_tests),
  pval_match = logical(n_tests)
)

cat("Running", n_tests, "comparison tests...\n\n")

for (i in seq_len(n_tests)) {
  r <- sample(4:8, 1)
  dat <- matrix(sample(0:8, r * 2, replace = TRUE), nrow = r)

  if (any(colSums(dat) == 0)) {
    dat[1, which(colSums(dat) == 0)] <- 1
  }

  t1 <- system.time(res_unsorted <- rx2_unsorted(dat))
  t2 <- system.time(res_sorted <- rx2_sorted(dat))

  results$test[i] <- i
  results$r[i] <- r
  results$N[i] <- sum(dat)
  results$nodes_unsorted[i] <- res_unsorted$nodes
  results$nodes_sorted[i] <- res_sorted$nodes
  results$time_unsorted[i] <- t1["elapsed"]
  results$time_sorted[i] <- t2["elapsed"]
  results$pval_match[i] <- abs(res_unsorted$pvalue - res_sorted$pvalue) < 1e-10

  if (i %% 20 == 0) {
    cat("Completed", i, "tests\n")
  }
}

cat("\n========== RESULTS ==========\n\n")

cat("P-value agreement:", sum(results$pval_match), "/", n_tests, "\n\n")

cat("Node counts:\n")
cat("  Unsorted - mean:", round(mean(results$nodes_unsorted), 1),
    ", median:", median(results$nodes_unsorted), "\n")
cat("  Sorted   - mean:", round(mean(results$nodes_sorted), 1),
    ", median:", median(results$nodes_sorted), "\n")
cat("  Ratio (sorted/unsorted):",
    round(mean(results$nodes_sorted) / mean(results$nodes_unsorted), 3), "\n\n")

cat("Timing (seconds):\n")
cat("  Unsorted - total:", round(sum(results$time_unsorted), 3), "\n")
cat("  Sorted   - total:", round(sum(results$time_sorted), 3), "\n")
cat("  Ratio (sorted/unsorted):",
    round(sum(results$time_sorted) / sum(results$time_unsorted), 3), "\n\n")

cat("Cases where sorting helped (fewer nodes):",
    sum(results$nodes_sorted < results$nodes_unsorted), "\n")
cat("Cases where sorting hurt (more nodes):",
    sum(results$nodes_sorted > results$nodes_unsorted), "\n")
cat("Cases with no difference:",
    sum(results$nodes_sorted == results$nodes_unsorted), "\n\n")

# Show distribution by table size
cat("By number of rows:\n")
for (rval in 4:8) {
  idx <- results$r == rval
  if (sum(idx) > 0) {
    cat("  r =", rval, ": n =", sum(idx),
        ", node ratio =", round(mean(results$nodes_sorted[idx]) /
                                 mean(results$nodes_unsorted[idx]), 3), "\n")
  }
}

# Show top 5 cases where sorting helped most
cat("\nTop 5 cases where sorting reduced nodes most:\n")
results$node_reduction <- results$nodes_unsorted - results$nodes_sorted
top5 <- head(results[order(-results$node_reduction), ], 5)
for (j in seq_len(nrow(top5))) {
  cat("  Test", top5$test[j], ": r =", top5$r[j],
      ", unsorted =", top5$nodes_unsorted[j],
      ", sorted =", top5$nodes_sorted[j],
      ", reduction =", top5$node_reduction[j], "\n")
}

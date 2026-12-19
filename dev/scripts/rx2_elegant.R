#' Fisher's Exact Test for r x 2 Contingency Tables
#'
#' Elegant implementation exploiting C=2 structure per rx2_mathematical_analysis.tex
#'
#' Key insight: For C=2, max and min probability tables have CLOSED FORMS:
#' - Max prob: y_i in {floor(mu_i), ceil(mu_i)} where mu_i = R_i*A/N_sub
#' - Min prob (Corner Structure Theorem): At most one row has interior value.
#'   All other rows have y_i in {0, R_i}.
#'
#' Optimization: min_prob uses DP-based subset sum O(r^2 * A) instead of O(r * 2^r).
#' Key insight: All pure corner solutions have identical probability, so we only
#' need to find ONE (if it exists). For slack row selection, we maximize binomial
#' penalty C(R_k, slack_val) to minimize overall probability.

rx2_elegant <- function(dat) {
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

  # ==========================================================================
  # Max probability table for rows k:r given prefix y[1:k-1]
  # ==========================================================================
  # For c=2, y_i in {floor(mu_i), ceil(mu_i)} where mu_i = R_i*A/N_sub.
  # Search over all valid combinations (constrained by Joe's bounds).
  # ==========================================================================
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

  # ==========================================================================
  # Min probability table for rows k:r given prefix y[1:k-1]
  # ==========================================================================
  # Corner Structure Theorem: Min prob table has at most 1 interior value.
  # All other rows have y_i in {0, R_i}.
  #
  # Key insight: All pure corner solutions have IDENTICAL probability because
  # C(R_i, 0) = C(R_i, R_i) = 1 for all i. So we only need to find ONE.
  #
  # Algorithm: O(nr * A) DP-based subset sum
  # 1. Use DP to check if pure corner solution exists (sum of subset of R = A)
  # 2. If exists, return that probability (any valid corner config works)
  # 3. Otherwise, for each potential slack row k, use DP on remaining rows
  #    to find valid slack values, then pick the one maximizing C(R_k, slack)
  # ==========================================================================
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

    # DP for subset sum: dp[s+1] = TRUE if sum s is achievable with corners
    # Also track one valid configuration via backpointer
    dp <- rep(FALSE, N_sub + 1L)
    dp[1L] <- TRUE
    parent <- rep(-1L, N_sub + 1L)
    row_used <- rep(0L, N_sub + 1L)

    for (i in seq_len(nr)) {
      Ri <- R_sub[i]
      for (s in seq(N_sub, Ri, by = -1L)) {
        if (dp[s - Ri + 1L] && !dp[s + 1L]) {
          dp[s + 1L] <- TRUE
          parent[s + 1L] <- s - Ri
          row_used[s + 1L] <- i
        }
      }
    }

    # Check for pure corner solution
    if (dp[A + 1L]) {
      y_trial <- integer(nr)
      s <- A
      while (s > 0L) {
        i <- row_used[s + 1L]
        y_trial[i] <- R_sub[i]
        s <- parent[s + 1L]
      }
      y[rows] <- y_trial
      return(calc_prob(y))
    }

    # No pure corner solution - need one slack row
    # For each potential slack row k, build DP excluding k
    best_p <- Inf

    for (k in seq_len(nr)) {
      R_k <- R_sub[k]
      R_other <- R_sub[-k]
      N_other <- sum(R_other)

      if (length(R_other) == 0L) next

      # DP for subset sum on rows other than k
      dp_k <- rep(FALSE, N_other + 1L)
      dp_k[1L] <- TRUE
      parent_k <- rep(-1L, N_other + 1L)
      row_used_k <- rep(0L, N_other + 1L)

      for (j in seq_along(R_other)) {
        Rj <- R_other[j]
        for (s in seq(N_other, Rj, by = -1L)) {
          if (dp_k[s - Rj + 1L] && !dp_k[s + 1L]) {
            dp_k[s + 1L] <- TRUE
            parent_k[s + 1L] <- s - Rj
            row_used_k[s + 1L] <- j
          }
        }
      }

      # Find valid slack values: need dp_k[A - slack] = TRUE
      # where 0 < slack < R_k (strict interior)
      # To minimize probability, we want to MINIMIZE C(R_k, slack)
      # The minimum C(R_k, k) occurs at k=1 or k=R_k-1 (edges)
      # Skip if R_k <= 1 (no valid interior slack values)
      if (R_k <= 1L) next

      best_slack <- -1L
      best_penalty <- Inf

      for (slack in seq_len(R_k - 1L)) {
        other_sum <- A - slack
        if (other_sum >= 0L && other_sum <= N_other && dp_k[other_sum + 1L]) {
          penalty <- lg(R_k) - lg(slack) - lg(R_k - slack)
          if (penalty < best_penalty) {
            best_penalty <- penalty
            best_slack <- slack
          }
        }
      }

      if (best_slack > 0L) {
        other_sum <- A - best_slack
        y_trial <- integer(nr)
        y_trial[k] <- best_slack

        other_indices <- setdiff(seq_len(nr), k)
        s <- other_sum
        while (s > 0L) {
          j <- row_used_k[s + 1L]
          y_trial[other_indices[j]] <- R_other[j]
          s <- parent_k[s + 1L]
        }

        y[rows] <- y_trial
        p <- calc_prob(y)
        if (p < best_p) best_p <- p
      }
    }

    best_p
  }

  # ==========================================================================
  # Network traversal with pruning
  # ==========================================================================
  pv <- 1

  trv <- function(k, dec, x, C_rem, y, ppp, N_rem, xc, inc) {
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

  pv
}

if (sys.nframe() == 0) {
  dat1 <- structure(c(0, 1, 3, 0, 2, 0, 1, 1), .Dim = c(4L, 2L))
  dat2 <- structure(c(2L, 0L, 1L, 2L, 0L, 1L, 2L, 1L), .Dim = c(4L, 2L))

  cat("Test 1 (expected ~0.2571429):\n")
  cat("  rx2_elegant:", rx2_elegant(dat1), "\n")
  cat("  fisher.test:", fisher.test(dat1)$p.value, "\n")

  cat("\nTest 2 (expected ~0.5714):\n")
  cat("  rx2_elegant:", rx2_elegant(dat2), "\n")
  cat("  fisher.test:", fisher.test(dat2)$p.value, "\n")
}

#' Fisher's Exact Test for r x 2 Contingency Tables
#'
#' Optimized implementation based on rx2_mathematical_analysis.tex
#'
#' Optimizations applied:
#' - Log-factorial caching: O(T) precomputation eliminates redundant lgamma calls
#' - joemn: O(r log r) greedy via Theorem 4.7 (process rows by decreasing R_i)
#' - Environment-based state replaces global variables
#' - Replaced ifelse() with if/else for scalar conditionals
#'
#' Note: joemx uses recursive search to find specific configuration needed by
#' traversal algorithm. The closed-form solution gives correct probability but
#' different configuration that affects traversal order.

rx2_joe <- function(dat) {
  r <- nrow(dat)
  R <- rowSums(dat)
  C <- colSums(dat)
  N <- sum(R)

  lgamma_cache <- lgamma(seq_len(N + 2))
  lg <- function(x) lgamma_cache[x + 1]

  cns <- sum(lg(R)) + sum(lg(C)) - lg(N)

  calc_prob <- function(y) {
    exp(cns - sum(lg(y)) - sum(lg(R - y)))
  }

  obs <- calc_prob(dat[, 1])
  tol <- obs * 64 * .Machine$double.eps

  env <- new.env(parent = emptyenv())
  env$pv <- 1
  env$mxp <- 0
  env$mxy <- integer(r)
  env$mnp <- 1
  env$mny <- integer(r)

  joemx <- function(k, dec, x, C_rem, N_rem, y) {
    d <- r - (k - 1)
    if (k == r) {
      y[r] <- C_rem
      yp <- calc_prob(y)
      if (env$mxp < yp) {
        env$mxy <- y
        env$mxp <- yp
      }
      return(invisible(NULL))
    }

    C0 <- C_rem
    y0 <- y
    N0 <- N_rem

    xup <- floor((R[k] + 1) * (C_rem + d - 1) / (N_rem + d))
    xlo <- ceiling(((R[k] + 1) * (C_rem + 1) / (N_rem + d)) - 1)

    if (C_rem == 0) {
      xlo <- 0
      xup <- 0
    }

    if (x > xup) return(invisible(NULL))

    if (dec) x <- xlo

    y[k] <- x
    C_rem <- C_rem - x
    N_rem <- N_rem - R[k]

    joemx(k + 1, TRUE, 0, C_rem, N_rem, y)
    joemx(k, FALSE, x + 1, C0, N0, y0)

    invisible(NULL)
  }

  # DP-based min_prob function replacing joemn greedy algorithm
  # Uses Corner Structure Theorem: min prob table has at most 1 interior value
  min_prob <- function(rows, A, N_sub, y) {
    nr <- length(rows)
    if (nr == 0L) {
      env$mnp <- calc_prob(y)
      return(invisible(NULL))
    }
    if (nr == 1L) {
      y[rows] <- A
      env$mnp <- calc_prob(y)
      return(invisible(NULL))
    }

    R_sub <- R[rows]

    if (A == 0L) {
      y[rows] <- 0L
      env$mnp <- calc_prob(y)
      return(invisible(NULL))
    }
    if (A == N_sub) {
      y[rows] <- R_sub
      env$mnp <- calc_prob(y)
      return(invisible(NULL))
    }

    # DP for subset sum: dp[s+1] = TRUE if sum s is achievable with corners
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
      env$mnp <- calc_prob(y)
      return(invisible(NULL))
    }

    # No pure corner solution - need one slack row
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

    env$mnp <- best_p
    invisible(NULL)
  }

  trv <- function(k, dec, x, C_rem, y, ppp, N_rem, xc, inc) {
    if (k == r) {
      y[r] <- C_rem
      p <- calc_prob(y)
      if (p - obs > tol) env$pv <- env$pv - p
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

    if (r - k > 1) {
      env$mxp <- 0
      joemx(k + 1, TRUE, 0, C_rem, N_rem, y)

      env$mnp <- 1
      min_prob((k + 1):r, C_rem, N_rem, y)

      if (env$mnp - obs > tol) {
        env$pv <- env$pv - ppp
        trv(k, FALSE, x + inc, C0, y0, ppp0, N0, xc, inc)
        return(invisible(NULL))
      }

      if (env$mxp - obs <= tol) {
        trv(k, FALSE, x + inc, C0, y0, ppp0, N0, xc, inc)
        return(invisible(NULL))
      }
    }

    trv(k + 1, TRUE, 0L, C_rem, y, ppp, N_rem, 0L, 1L)
    trv(k, FALSE, x + inc, C0, y0, ppp0, N0, xc, inc)

    invisible(NULL)
  }

  env$mxp <- 0
  joemx(1, TRUE, 0, C[1], N, dat[, 1])

  trv(1, TRUE, env$mxy[1], C[1], dat[, 1], 1, N, 0, 1L)

  env$pv
}

if (sys.nframe() == 0) {
  dat1 <- structure(c(0, 1, 3, 0, 2, 0, 1, 1), .Dim = c(4L, 2L))
  dat2 <- structure(c(2L, 0L, 1L, 2L, 0L, 1L, 2L, 1L), .Dim = c(4L, 2L))

  cat("Test 1 (expected ~0.2571429):\n")
  cat("  rx2_joe:", rx2_joe(dat1), "\n")
  cat("  fisher.test:", fisher.test(dat1)$p.value, "\n")

  cat("\nTest 2 (expected ~0.5714):\n")
  cat("  rx2_joe:", rx2_joe(dat2), "\n")
  cat("  fisher.test:", fisher.test(dat2)$p.value, "\n")
}

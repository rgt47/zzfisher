#' Component-level profiling: rx2_elegant vs rx2_joe
#'
#' Isolates and times each major component:
#' - max_prob / joemx: finding maximum probability configuration
#' - min_prob / joemn: finding minimum probability configuration

source("rx2_elegant.R")
source("rx2_joe.R")

# =============================================================================
# Profiling via full algorithm runs with instrumented timing
# =============================================================================

# Instrument rx2_elegant to capture component times
rx2_elegant_instrumented <- function(dat) {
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

  # Timing accumulators
  time_max <- 0
  time_min <- 0
  calls_max <- 0L
  calls_min <- 0L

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

      t1 <- proc.time()["elapsed"]
      mxp <- max_prob(rows_remain, C_rem, N_rem, y)
      time_max <<- time_max + (proc.time()["elapsed"] - t1)
      calls_max <<- calls_max + 1L

      t2 <- proc.time()["elapsed"]
      mnp <- min_prob(rows_remain, C_rem, N_rem, y)
      time_min <<- time_min + (proc.time()["elapsed"] - t2)
      calls_min <<- calls_min + 1L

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

  list(pv = pv, time_max = time_max, time_min = time_min,
       calls_max = calls_max, calls_min = calls_min)
}

# Instrument rx2_joe similarly
rx2_joe_instrumented <- function(dat) {
  r <- nrow(dat)
  R <- rowSums(dat)
  C <- colSums(dat)
  N <- sum(R)
  tol <- .Machine$double.eps^0.5

  lgamma_cache <- lgamma(seq_len(N + 2))
  lg <- function(x) lgamma_cache[x + 1]

  cns <- sum(lg(R)) + sum(lg(C)) - lg(N)

  calc_prob <- function(y) {
    exp(cns - sum(lg(y)) - sum(lg(R - y)))
  }

  obs <- calc_prob(dat[, 1])

  env <- new.env(parent = emptyenv())
  env$pv <- 1
  env$mxp <- 0
  env$mxy <- integer(r)
  env$mnp <- 1
  env$mny <- integer(r)

  # Timing accumulators
  time_max <- 0
  time_min <- 0
  calls_max <- 0L
  calls_min <- 0L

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

  joemn <- function(k_mn, dec, R0, C_mn, N_mn, y, d) {
    if (k_mn == r) {
      y[!is.na(R0)] <- C_mn
      yp <- calc_prob(y)
      if (yp < env$mnp) {
        env$mny <- y
        env$mnp <- yp
      }
      return(invisible(NULL))
    }

    R00 <- R0
    C0 <- C_mn
    N0 <- N_mn
    y0 <- y

    if (d > 0) R0[1:d] <- NA
    rk <- which.max(R0)
    y[rk] <- if (dec) min(R0[rk], C_mn) else R0[rk] - min(R0[rk], N_mn - C_mn)
    N_mn <- N_mn - R0[rk]
    R0[rk] <- NA
    C_mn <- C_mn - y[rk]

    joemn(k_mn + 1L, TRUE, R0, C_mn, N_mn, y, d)
    if (!dec) return(invisible(NULL))
    joemn(k_mn, FALSE, R00, C0, N0, y0, d)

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
      xc <- env$mxy[k]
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
      t1 <- proc.time()["elapsed"]
      env$mxp <- 0
      joemx(k + 1, TRUE, 0, C_rem, N_rem, y)
      time_max <<- time_max + (proc.time()["elapsed"] - t1)
      calls_max <<- calls_max + 1L

      t2 <- proc.time()["elapsed"]
      env$mnp <- 1
      joemn(k + 1L, TRUE, R, C_rem, N_rem, y, k)
      time_min <<- time_min + (proc.time()["elapsed"] - t2)
      calls_min <<- calls_min + 1L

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

    trv(k + 1, TRUE, x + inc, C_rem, y, ppp, N_rem, xc, 1L)
    trv(k, FALSE, x + inc, C0, y0, ppp0, N0, xc, inc)

    invisible(NULL)
  }

  env$mxp <- 0
  joemx(1, TRUE, 0, C[1], N, dat[, 1])

  trv(1, TRUE, env$mxy[1], C[1], dat[, 1], 1, N, 0, 1L)

  list(pv = env$pv, time_max = time_max, time_min = time_min,
       calls_max = calls_max, calls_min = calls_min)
}

# =============================================================================
# Run profiling
# =============================================================================

if (sys.nframe() == 0) {
  set.seed(42)
  n_tables <- 30

  tables <- lapply(1:n_tables, function(i) {
    r <- sample(4:7, 1)
    dat <- matrix(sample(0:6, r * 2, replace = TRUE), nrow = r)
    if (any(colSums(dat) == 0)) dat[1, which(colSums(dat) == 0)] <- 1
    dat
  })

  cat("=== Component Profiling ===\n\n")
  cat("Testing", n_tables, "random tables\n\n")

  elegant_results <- list(time_max = 0, time_min = 0, calls_max = 0, calls_min = 0)
  joe_results <- list(time_max = 0, time_min = 0, calls_max = 0, calls_min = 0)

  for (i in seq_along(tables)) {
    dat <- tables[[i]]

    res_e <- rx2_elegant_instrumented(dat)
    elegant_results$time_max <- elegant_results$time_max + res_e$time_max
    elegant_results$time_min <- elegant_results$time_min + res_e$time_min
    elegant_results$calls_max <- elegant_results$calls_max + res_e$calls_max
    elegant_results$calls_min <- elegant_results$calls_min + res_e$calls_min

    res_j <- rx2_joe_instrumented(dat)
    joe_results$time_max <- joe_results$time_max + res_j$time_max
    joe_results$time_min <- joe_results$time_min + res_j$time_min
    joe_results$calls_max <- joe_results$calls_max + res_j$calls_max
    joe_results$calls_min <- joe_results$calls_min + res_j$calls_min

    if (i %% 10 == 0) cat("  Completed", i, "tables\n")
  }

  cat("\n=== Results ===\n\n")

  cat("Total time (seconds):\n")
  cat(sprintf("  %-25s max: %8.4f, min: %8.4f\n",
              "elegant:", elegant_results$time_max, elegant_results$time_min))
  cat(sprintf("  %-25s max: %8.4f, min: %8.4f\n",
              "joe:", joe_results$time_max, joe_results$time_min))

  cat("\nTotal calls:\n")
  cat(sprintf("  %-25s max: %6d, min: %6d\n",
              "elegant:", elegant_results$calls_max, elegant_results$calls_min))
  cat(sprintf("  %-25s max: %6d, min: %6d\n",
              "joe:", joe_results$calls_max, joe_results$calls_min))

  cat("\nTime per call (microseconds):\n")
  cat(sprintf("  %-25s max: %8.2f, min: %8.2f\n",
              "elegant:",
              1e6 * elegant_results$time_max / elegant_results$calls_max,
              1e6 * elegant_results$time_min / elegant_results$calls_min))
  cat(sprintf("  %-25s max: %8.2f, min: %8.2f\n",
              "joe:",
              1e6 * joe_results$time_max / joe_results$calls_max,
              1e6 * joe_results$time_min / joe_results$calls_min))

  cat("\nSpeedup (elegant time / joe time):\n")
  cat(sprintf("  max_prob vs joemx: %.2fx slower\n",
              elegant_results$time_max / joe_results$time_max))
  cat(sprintf("  min_prob vs joemn: %.2fx slower\n",
              elegant_results$time_min / joe_results$time_min))

  cat("\nBreakdown of time by component:\n")
  elegant_total <- elegant_results$time_max + elegant_results$time_min
  joe_total <- joe_results$time_max + joe_results$time_min
  cat(sprintf("  elegant: total %.4fs (max: %.1f%%, min: %.1f%%)\n",
              elegant_total,
              100 * elegant_results$time_max / elegant_total,
              100 * elegant_results$time_min / elegant_total))
  cat(sprintf("  joe:     total %.4fs (max: %.1f%%, min: %.1f%%)\n",
              joe_total,
              100 * joe_results$time_max / joe_total,
              100 * joe_results$time_min / joe_total))
}

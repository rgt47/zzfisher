# benchmark_v2.R
# Compare rx2 (original) vs rx2_v2 (with S3 and S5) vs fisher.test

# Define rx2 functions inline to avoid test code pollution from source files

# ===== Original rx2 =====
joemn <- function(k, dec, R0, C, N, y, d) {
  if (k == length(y)) {
    y[!is.na(R0)] <- C
    yp <- exp(cns - sum(lgamma(y + 1)) - sum(lgamma(R - y + 1)))
    if (yp < mnp) {
      mny <<- y
      mnp <<- yp
    }
    return(0)
  }
  R00 <- R0
  C0 <- C
  N0 <- N
  y0 <- y
  if (d > 0) R0[1:d] <- NA
  rk <- which.max(R0)
  y[rk] <- ifelse(dec, min(R0[rk], C), R0[rk] - min(R0[rk], N - C))
  N <- N - R0[rk]
  R0[rk] <- NA
  C <- C - y[rk]
  joemn(k + 1, 1, R0, C, N, y, d)
  if (!dec) return(0)
  joemn(k, 0, R00, C0, N0, y, d)
  return(0)
}

joemx <- function(k, dec, x, C, N, y) {
  d <- r - (k - 1)
  if (k == r) {
    y[r] <- C
    yp <- exp(cns - sum(lgamma(y + 1)) - sum(lgamma(R - y + 1)))
    if (mxp < yp) {
      mxy <<- y
      mxp <<- yp
    }
    return(0)
  }
  C0 <- C
  y0 <- y
  N0 <- N
  xup <- floor((R[k] + 1) * (C + d - 1) / (N + d))
  xlo <- ceiling(((R[k] + 1) * (C + 1) / (N + d)) - 1)
  if (C == 0) xlo <- xup <- 0
  if (x > xup) return(0)
  if (dec) x <- xlo
  y[k] <- x
  C <- C - x
  N <- N - R[k]
  joemx(k + 1, 1, 0, C, N, y)
  joemx(k, 0, x + 1, C0, N0, y0)
  return(0)
}

trv <- function(k, dec, x, C, y, ppp, N, xc, inc) {
  if (k == r) {
    y[r] <- C
    p <- exp(cns - sum(lgamma(y + 1)) - sum(lgamma(R - y + 1)))
    if (p > obs * (1 + tol)) pv <<- pv - p
    return(0)
  }
  C0 <- C
  y0 <- y
  N0 <- N
  ppp0 <- ppp
  xlo <- max(0, C - sum(R[(k + 1):r]))
  xup <- min(R[k], C)
  if (dec) xc <- x <- mxy[k]
  if (x < xlo) return(0)
  if (x > xup) {
    trv(k, 0, xc - 1, C0, y0, ppp0, N0, xc, -1)
    return(0)
  }
  y[k] <- x
  pp <- dhyper(x, C, N - C, R[k])
  ppp <- ppp * pp
  C <- C - x
  N <- sum(R[(k + 1):r])
  if (r - k > 1) {
    mxp <<- 0
    joemx(k + 1, 1, 0, C, N, y)
    mnp <<- 1
    joemn(k + 1, 1, R, C, N, y, k)
    if (mnp > obs * (1 + tol)) {
      pv <<- pv - ppp
      trv(k, 0, x + inc, C0, y0, ppp0, N0, xc, inc)
      return(0)
    }
    if (mxp <= obs * (1 + tol)) {
      trv(k, 0, x + inc, C0, y0, ppp0, N0, xc, inc)
      return(0)
    }
  }
  trv(k + 1, 1, x + inc, C, y, ppp, N, xc, 1)
  trv(k, 0, x + inc, C0, y0, ppp0, N0, xc, inc)
  return(0)
}

rx2 <- function(dat) {
  pv <<- 1
  tol <<- .Machine$double.eps^0.5
  r <<- nrow(dat)
  R <<- apply(dat, 1, sum)
  C <- apply(dat, 2, sum)
  N <- sum(R)
  cns <<- sum(lgamma(R + 1)) + sum(lgamma(C + 1)) - lgamma(sum(dat) + 1)
  obs <<- exp(cns - sum(lgamma(dat + 1)))
  mxp <<- 0
  joemx(1, 1, 0, C[1], N, dat[, 1])
  trv(1, 1, mxy[1], C[1], dat[, 1], 1, N, xc, 1)
  return(pv)
}

# ===== Version 2 with S3 and S5 =====
# Source v2 from package R directory (run from package root)
source("R/tree_v2.R")

# Verify correctness first (using relative tolerance)
verify <- function(dat, rel_tol = 1e-6) {
  p1 <- rx2(dat)
  p2 <- rx2_v2(dat)
  p3 <- fisher.test(dat)$p.value

  # Relative difference
  rel_diff_1 <- abs(p1 - p3) / max(abs(p3), 1e-15)
  rel_diff_2 <- abs(p2 - p3) / max(abs(p3), 1e-15)

  ok <- rel_diff_1 < rel_tol && rel_diff_2 < rel_tol
  if (!ok) {
    cat("MISMATCH (rel_diff =", max(rel_diff_1, rel_diff_2), "):\n")
    cat("  rx2:        ", p1, "\n")
    cat("  rx2_v2:     ", p2, "\n")
    cat("  fisher.test:", p3, "\n")
    cat("  table:\n")
    print(dat)
    cat("\n")
  }
  ok
}

# Benchmark one table
benchmark_one <- function(dat, n_rep = 10) {
  # Correctness check
  if (!verify(dat)) {
    return(NULL)
  }

  # Timing
  t1 <- system.time(for (i in 1:n_rep) rx2(dat))["elapsed"] / n_rep
  t2 <- system.time(for (i in 1:n_rep) rx2_v2(dat))["elapsed"] / n_rep
  t3 <- system.time(for (i in 1:n_rep) fisher.test(dat))["elapsed"] / n_rep

  # Table characteristics
  R <- rowSums(dat)
  C <- colSums(dat)
  N <- sum(dat)

  # Extremity ratio (approximate)
  cns <- sum(lgamma(R + 1)) + sum(lgamma(C + 1)) - lgamma(N + 1)
  p_obs <- exp(cns - sum(lgamma(dat + 1)))

  list(
    r = nrow(dat),
    N = N,
    C1 = C[1],
    C_ratio = min(C) / max(C),
    cv_R = sd(R) / mean(R),
    p_obs = p_obs,
    time_rx2 = t1,
    time_rx2_v2 = t2,
    time_fexact = t3,
    speedup_v2 = t1 / t2,
    speedup_vs_fexact = t3 / t2
  )
}

# Generate random r x 2 table with given characteristics
random_table <- function(r, N, C1_frac = 0.5, heterogeneity = 1) {
  C1 <- round(N * C1_frac)
  C2 <- N - C1

  # Generate row margins with controlled heterogeneity
  if (heterogeneity == 0) {
    R <- rep(N / r, r)
  } else {
    R <- rgamma(r, shape = 1 / heterogeneity, rate = 1)
    R <- round(R / sum(R) * N)
  }
  # Adjust to ensure sum is exactly N
  R[1] <- R[1] + (N - sum(R))
  R <- pmax(R, 1)

  # Generate first column respecting constraints
  y <- numeric(r)
  remaining <- C1
  for (i in 1:(r - 1)) {
    max_i <- min(R[i], remaining)
    min_i <- max(0, remaining - sum(R[(i + 1):r]))
    if (min_i > max_i) min_i <- max_i
    y[i] <- sample(min_i:max_i, 1)
    remaining <- remaining - y[i]
  }
  y[r] <- remaining

  dat <- cbind(y, R - y)
  if (any(dat < 0)) return(NULL)
  dat
}

# Run benchmark suite
run_benchmark <- function() {
  results <- list()
  idx <- 1

  cat("Running benchmarks...\n")

  # Vary r (number of rows) - start small

  for (r in c(4, 6, 8)) {
    for (N in c(20, 50, 100)) {
      for (C1_frac in c(0.1, 0.3, 0.5)) {
        for (het in c(0.5, 1, 2)) {
          for (rep in 1:3) {
            dat <- random_table(r, N, C1_frac, het)
            if (is.null(dat)) next

            res <- tryCatch(
              benchmark_one(dat, n_rep = 5),
              error = function(e) NULL
            )

            if (!is.null(res)) {
              results[[idx]] <- res
              idx <- idx + 1
            }
          }
        }
      }
    }
    cat("  Completed r =", r, "\n")
  }

  # Convert to data frame
  df <- do.call(rbind, lapply(results, as.data.frame))
  df
}

# Main
cat("Verification tests:\n")
dat1 <- structure(c(0, 1, 3, 0, 2, 0, 1, 1), .Dim = c(4L, 2L))
dat2 <- structure(c(2L, 0L, 1L, 2L, 0L, 1L, 2L, 1L), .Dim = c(4L, 2L))
cat("  Test 1:", ifelse(verify(dat1), "PASS", "FAIL"), "\n")
cat("  Test 2:", ifelse(verify(dat2), "PASS", "FAIL"), "\n")

cat("\nBenchmark results:\n")
df <- run_benchmark()

cat("\nSummary:\n")
cat("  Mean speedup (v2 vs original):", mean(df$speedup_v2, na.rm = TRUE), "\n")
cat("  Mean speedup (v2 vs FEXACT):  ", mean(df$speedup_vs_fexact, na.rm = TRUE), "\n")

cat("\nSpeedup by column ratio (C1/C2 balance):\n")
print(aggregate(speedup_v2 ~ cut(C_ratio, breaks = c(0, 0.3, 0.7, 1)),
                data = df, FUN = mean))

cat("\nSpeedup by row heterogeneity:\n")
print(aggregate(speedup_v2 ~ cut(cv_R, breaks = c(0, 0.5, 1, Inf)),
                data = df, FUN = mean))

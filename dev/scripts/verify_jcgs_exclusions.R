# verify_jcgs_exclusions.R
#
# Accounts for the tables dropped by two studies of the JCGS
# manuscript (analysis/report/05-jcgs/), without timing anything.
# Neither original script recorded its exclusions.
#
# Part A replays the random stream of tas_pruning_study.R (seed
# 20260804) and records, per design and cell, how many drawn
# tables were dropped for an empty column and how many for a
# reference set above the 2e5 enumeration cap. The replay is
# checked table by table against the stored
# tas_pruning_tables.csv and tas_exactness.csv; a mismatch stops
# the script.
#
# Part B replays the draws of benchmark_wrapper_stripped.R (seed
# 20260411; that script timed inside forked children, which do
# not advance the parent's stream). For every drawn table it
# records why it would be dropped, and, for the kept tables, the
# relative agreement of the timed traversal (.rx2_tree_memo_c)
# with the network specialization and with FEXACT at its default
# workspace. The kept counts are checked against the stored
# manuscript_wrapper_stripped.csv.
#
# Usage (from the inner repo root; a few minutes, no timing):
#   Rscript analysis/scripts/verify_jcgs_exclusions.R
#
# Output (in BENCH_OUT_DIR, default analysis/data/derived_data):
#   tas_pruning_exclusions.csv
#   wrapper_stripped_agreement.csv

suppressMessages(pkgload::load_all(quiet = TRUE))
out_dir <- Sys.getenv("BENCH_OUT_DIR", "analysis/data/derived_data")
dd <- "analysis/data/derived_data"

rand_equal <- function(m, rho) {
  R <- rep(rho, m)
  y <- vapply(R, function(ri) sample.int(ri + 1L, 1L) - 1L, integer(1))
  cbind(y, R - y)
}

# Number of y with 0 <= y_i <= r_i and sum c1, by convolution.
ref_count <- function(dat) {
  r <- rowSums(dat)
  c1 <- sum(dat[, 1])
  poly <- 1
  for (ri in r) poly <- stats::convolve(poly, rep(1, ri + 1),
                                        type = "open")
  round(rev(poly)[c1 + 1])
}

# ---- Part A: pruning study -------------------------------------------

set.seed(20260804)
study_a <- list()
for (m in 2:5) for (i in 1:25) {
  rho <- sample(2:6, 1)
  dat <- rand_equal(m, rho)
  if (any(colSums(dat) == 0)) next
  study_a[[length(study_a) + 1L]] <- c(m = m, rho = rho,
                                       ref = ref_count(dat))
}
study_a <- as.data.frame(do.call(rbind, study_a))
exact <- read.csv(file.path(dd, "tas_exactness.csv"))
k <- nrow(study_a)
stopifnot(all(exact$m[seq_len(k)] == study_a$m),
          all(exact$rho[seq_len(k)] == study_a$rho),
          all(exact$ref_size[seq_len(k)] == study_a$ref))

draws <- list()
for (m in 3:7) for (rho in c(2, 3, 4, 5, 8)) for (rep in 1:40) {
  draws[[length(draws) + 1L]] <- list(m = m, rho = rho,
                                      dat = rand_equal(m, rho))
}
null_draws <- lapply(draws, function(d) {
  if (any(colSums(d$dat) == 0)) return(d)
  d$dat <- r2dtable(1, rowSums(d$dat), colSums(d$dat))[[1]]
  d
})

classify <- function(dl, design) {
  do.call(rbind, lapply(dl, function(d) {
    zero <- any(colSums(d$dat) == 0)
    sz <- if (zero) NA_real_ else ref_count(d$dat)
    data.frame(design = design, m = d$m, rho = d$rho,
               reason = if (zero) "zero_column" else
                 if (sz > 2e5) "over_cap" else "kept",
               ref_size = sz, c1 = sum(d$dat[, 1]))
  }))
}
cls <- rbind(classify(draws, "uniform"), classify(null_draws, "null"))
ptab <- read.csv(file.path(dd, "tas_pruning_tables.csv"))
kept <- cls[cls$reason == "kept", ]
stopifnot(nrow(kept) == nrow(ptab),
          all(kept$design == ptab$design), all(kept$m == ptab$m),
          all(kept$rho == ptab$rho), all(kept$ref_size == ptab$ref_size))

excl <- aggregate(cbind(n_drawn = 1, n_zero = reason == "zero_column",
                        n_over_cap = reason == "over_cap",
                        n_kept = reason == "kept") ~ design + m + rho,
                  cls, sum)
cap_c1 <- aggregate(c1 ~ design + m + rho,
                    cls[cls$reason == "over_cap", ],
                    function(x) paste(range(x), collapse = "-"))
names(cap_c1)[4] <- "over_cap_c1_range"
excl <- merge(excl, cap_c1, all.x = TRUE)
excl <- excl[order(excl$design, excl$m, excl$rho), ]
write.csv(excl, file.path(out_dir, "tas_pruning_exclusions.csv"),
          row.names = FALSE)
cat("Part A: replay matches the stored tables.\n")
print(excl[excl$n_kept < excl$n_drawn, ], row.names = FALSE)

# ---- Part B: wrapper-stripped study ----------------------------------

ns <- asNamespace("fisherexacttestrx2")
tree_k <- get(".rx2_tree_memo_c", ns)
sweep_k <- get(".rx2_net_sweep_cpp", ns)
C_Fexact <- stats:::C_Fexact
fexact_raw <- function(xi) .Call(C_Fexact, xi, c(-1, 100, 0), 2e5, 30L)

set.seed(20260411)
grid <- expand.grid(m = c(3, 4, 5, 6, 7, 8), rho = c(2, 3, 4, 5, 8, 10))
rows <- list()
for (g in seq_len(nrow(grid))) {
  for (i in 1:15) {
    dat <- rand_equal(grid$m[g], grid$rho[g])
    reason <- "kept"
    d_sweep <- d_fexact <- NA_real_
    if (any(colSums(dat) == 0)) {
      reason <- "zero_column"
    } else {
      xi <- dat
      storage.mode(xi) <- "integer"
      pf <- tryCatch(fexact_raw(xi), error = function(e) NA_real_)
      pw <- tryCatch(fisher.test(dat)$p.value, error = function(e) NA_real_)
      if (is.na(pf) || is.na(pw) || abs(pf - pw) > 1e-12) {
        reason <- "fexact_check"
      } else {
        pt <- tree_k(dat)
        ps <- sweep_k(dat)
        d_sweep <- abs(pt - ps) / ps
        d_fexact <- abs(pt - pf) / pf
      }
    }
    rows[[length(rows) + 1L]] <- data.frame(
      m = grid$m[g], rho = grid$rho[g], reason = reason,
      d_tree_sweep = d_sweep, d_tree_fexact = d_fexact)
  }
}
wb <- do.call(rbind, rows)
agr <- aggregate(cbind(n_drawn = 1, n_zero = reason == "zero_column",
                       n_fexact_check = reason == "fexact_check",
                       n_kept = reason == "kept") ~ m + rho, wb, sum)
mx <- aggregate(cbind(d_tree_sweep, d_tree_fexact) ~ m + rho,
                wb[wb$reason == "kept", ], max)
names(mx)[3:4] <- c("max_d_tree_sweep", "max_d_tree_fexact")
agr <- merge(agr, mx, all.x = TRUE)
st <- read.csv(file.path(dd, "manuscript_wrapper_stripped.csv"))
chk <- merge(agr, st[, c("m", "rho", "n_tables")])
stopifnot(all(chk$n_kept == chk$n_tables))
write.csv(agr[order(agr$m, agr$rho), ],
          file.path(out_dir, "wrapper_stripped_agreement.csv"),
          row.names = FALSE)
cat("\nPart B: kept counts match the stored study.\n")
print(agr[agr$n_kept < agr$n_drawn, ], row.names = FALSE)
cat(sprintf("max relative |tree - sweep|  : %.2e\n",
            max(agr$max_d_tree_sweep)))
cat(sprintf("max relative |tree - FEXACT| : %.2e\n",
            max(agr$max_d_tree_fexact)))

# ---- Part C: workspace study, unresolved failures --------------------
#
# The stored benchmark_workspace_fallback.R run skipped, uncounted,
# any table still failing at workspace 2e8, and its table stream
# cannot be replayed (microbenchmark() advanced the RNG between
# draws). This part draws the revised script's stream (seed
# 20260802, all 1,200 tables drawn before anything else) and counts
# default failures and failures at every workspace up to 2e8. It is
# a different draw from the stored one, from the same distribution.

set.seed(20260802)
rand_fb <- function(m) {
  R <- sample(2:30, m, replace = TRUE)
  y <- vapply(R, function(ri) sample.int(ri + 1L, 1L) - 1L, integer(1))
  cbind(y, R - y)
}
ws_grid <- c(2e5, 4e5, 1e6, 2e6, 5e6, 1e7, 2e7, 5e7, 1e8, 2e8)
fb_draw <- list()
for (m in 2:7) for (i in 1:200) fb_draw[[length(fb_draw) + 1L]] <-
  rand_fb(m)
fb_ws <- vapply(fb_draw, function(d) {
  if (any(colSums(d) == 0)) return(-1)
  for (w in ws_grid) {
    ok <- tryCatch({ fisher.test(d, workspace = w); TRUE },
                   error = function(e) FALSE)
    if (ok) return(w)
  }
  NA_real_
}, 0)
fbc <- data.frame(n_drawn = length(fb_ws),
                  n_zero = sum(fb_ws == -1, na.rm = TRUE),
                  n_default_fails = sum(is.na(fb_ws) | fb_ws > 2e5),
                  n_fail_2e8 = sum(is.na(fb_ws)))
write.csv(fbc, file.path(out_dir, "workspace_fallback_unresolved.csv"),
          row.names = FALSE)
cat("\nPart C: workspace failures in the revised draw\n")
print(fbc, row.names = FALSE)

# tree_memo_efficiency_study.R
#
# Two measurements motivating the efficiency review of
# src/rx2_tree_memo.c (docs/tree_memo_efficiency_review_*.md).
#
# E1: prefix-class collision at states.
#   At a state (k, budget a), the qualifying decision for a
#   completion depends on the path only through its prefix
#   probability. If many paths reaching a state share their prefix
#   probability (within FEXACT's tolerance), a state-level sweep
#   that groups paths into classes (the Clarkson-Fan-Joe PAST
#   device) decides whole groups at once. This experiment counts,
#   per state, paths reaching it versus distinct prefix-probability
#   classes. The ratio is the aggregation factor available to a
#   state-sweep kernel and unavailable to any path-wise traversal.
#
# E2: scan width versus straddle interval at expanded nodes.
#   At each node the kernel scans every feasible child, paying a
#   bound check per child. By concavity of both g_k(y) = log C(r_k, y)
#   and of the value function a -> max suffix log-mass (maximum of a
#   separable concave objective under a budget), the children whose
#   subtrees are NOT entirely inside the significance region form a
#   contiguous interval. This experiment measures, per expanded
#   node, the feasible width against the width of that interval;
#   the difference is the number of per-child bound checks a proven
#   two-sided cutoff would eliminate.
#
# Usage:
#   Rscript analysis/scripts/tree_memo_efficiency_study.R
#
# Output: analysis/data/derived_data/tree_memo_efficiency.csv

set.seed(20260805)

out_dir <- "analysis/data/derived_data"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

TOL <- 3.45254e-7

log_choose <- function(r, y) lgamma(r + 1) - lgamma(y + 1) - lgamma(r - y + 1)

rand_equal <- function(m, rho) {
  R <- rep(rho, m)
  y <- vapply(R, function(ri) sample.int(ri + 1L, 1L) - 1L, integer(1))
  cbind(y, R - y)
}

# Exact suffix max/min log-mass tables by DP (as in tas_pruning_study).
suffix_extrema <- function(r, cap) {
  m <- length(r)
  maxlp <- vector("list", m + 1L); minlp <- vector("list", m + 1L)
  maxlp[[m + 1L]] <- c(0, rep(-Inf, cap))
  minlp[[m + 1L]] <- c(0, rep(Inf, cap))
  for (k in m:1) {
    mx <- rep(-Inf, cap + 1L); mn <- rep(Inf, cap + 1L)
    for (a in 0:cap) {
      hi <- min(r[k], a)
      if (hi < 0) next
      for (y in 0:hi) {
        lc <- log_choose(r[k], y)
        nx <- maxlp[[k + 1L]][a - y + 1L]
        nn <- minlp[[k + 1L]][a - y + 1L]
        if (is.finite(nx) && lc + nx > mx[a + 1L]) mx[a + 1L] <- lc + nx
        if (is.finite(nn) && lc + nn < mn[a + 1L]) mn[a + 1L] <- lc + nn
      }
    }
    maxlp[[k]] <- mx; minlp[[k]] <- mn
  }
  list(max = maxlp, min = minlp)
}

analyze_table <- function(dat) {
  r <- rowSums(dat); cc <- colSums(dat); n <- sum(r); m <- length(r)
  if (cc[1] > cc[2]) { dat <- dat[, 2:1]; cc <- colSums(dat) }
  logD <- lgamma(cc[1] + 1) + lgamma(cc[2] + 1) - lgamma(n + 1)
  lp_obs <- logD + sum(log_choose(r, dat[, 1]))
  thresh <- lp_obs + log1p(TOL)
  ex <- suffix_extrema(r, cc[1])
  suffix_r <- rev(cumsum(rev(r)))

  # E1 accumulators: per (k, a): paths and distinct prefix classes.
  # Prefix class = prefix log-mass rounded to the FEXACT tolerance.
  paths <- list(); classes <- list()
  key <- function(k, a) paste(k, a)

  # E2 accumulators.
  widths <- integer(0); straddle <- integer(0)

  rec <- function(k, a, acc) {
    if (k > m) return(invisible(NULL))
    kk <- key(k, a)
    cls <- as.character(round(acc / TOL))
    paths[[kk]] <<- (if (is.null(paths[[kk]])) 0L else paths[[kk]]) + 1L
    if (is.null(classes[[kk]])) classes[[kk]] <<- character(0)
    if (!(cls %in% classes[[kk]])) classes[[kk]] <<- c(classes[[kk]], cls)

    hi_lp <- ex$max[[k]][a + 1L]
    lo_lp <- ex$min[[k]][a + 1L]
    if (!is.finite(hi_lp)) return(invisible(NULL))
    if (acc + hi_lp <= thresh) return(invisible(NULL))  # all accept: skip
    if (acc + lo_lp > thresh) return(invisible(NULL))   # all complement: bulk

    lo <- max(0, a - suffix_r[k] + r[k])
    hiy <- min(r[k], a)
    if (lo > hiy) return(invisible(NULL))

    # E2: which children are NOT entirely in the significance region?
    ys <- lo:hiy
    child_max <- vapply(ys, function(y) {
      nx <- if (k < m) ex$max[[k + 1L]][a - y + 1L] else
        (if (a - y == 0) 0 else -Inf)
      acc + log_choose(r[k], y) + nx
    }, numeric(1))
    live <- which(is.finite(child_max) & child_max > thresh)
    widths <<- c(widths, length(ys))
    straddle <<- c(straddle, if (length(live))
      max(live) - min(live) + 1L else 0L)
    stopifnot(length(live) == 0 ||
              all(diff(live) == 1))       # interval structure (concavity)

    for (y in ys) rec(k + 1L, a - y, acc + log_choose(r[k], y))
    invisible(NULL)
  }
  rec(1L, cc[1], logD)

  pth <- unlist(paths); cls <- lengths(classes)
  data.frame(
    m = m, rho = r[1],
    states = length(pth),
    total_path_visits = sum(pth),
    total_classes = sum(cls),
    aggregation_factor = sum(pth) / sum(cls),
    nodes_scanned = sum(widths),
    nodes_in_straddle = sum(straddle),
    scan_saving = if (sum(widths) > 0)
      1 - sum(straddle) / sum(widths) else NA_real_
  )
}

rows <- list()
for (m in c(4, 5, 6, 7)) {
  for (rho in c(3, 5, 8)) {
    for (i in 1:3) {
      dat <- rand_equal(m, rho)
      if (any(colSums(dat) == 0)) next
      rows[[length(rows) + 1L]] <- analyze_table(dat)
    }
  }
}
eff <- do.call(rbind, rows)
write.csv(eff, file.path(out_dir, "tree_memo_efficiency.csv"),
          row.names = FALSE)

cat("============ EFFICIENCY MEASUREMENTS ============\n\n")
cat("E1: state aggregation (paths reaching states vs prefix classes)\n")
agg <- aggregate(cbind(total_path_visits, total_classes,
                       aggregation_factor) ~ m, eff, median)
print(agg, row.names = FALSE)
cat(sprintf("\n  pooled median aggregation factor: %.1f\n",
            median(eff$aggregation_factor)))

cat("\nE2: sibling-scan cutoff (children scanned vs straddle interval)\n")
sc <- aggregate(cbind(nodes_scanned, nodes_in_straddle,
                      scan_saving) ~ m, eff, median)
print(sc, row.names = FALSE)
cat(sprintf("\n  pooled median scan saving: %.0f%% (over %d tables)\n",
            100 * median(eff$scan_saving, na.rm = TRUE),
            sum(!is.na(eff$scan_saving))))
cat("\n  (interval structure of live children asserted at every node)\n")
cat(sprintf("\nWrote tree_memo_efficiency.csv to %s\n", out_dir))

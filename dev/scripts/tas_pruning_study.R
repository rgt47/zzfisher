# tas_pruning_study.R
#
# Two studies for the JCGS manuscript (analysis/report/05-jcgs/).
#
# STUDY A: exactness against an independent oracle.
#   The reference set is enumerated completely in R, with no pruning
#   and no shared code with the compiled kernels, and the p-value is
#   formed directly from the definition. This is an independent
#   oracle in a sense that comparison against stats::fisher.test is
#   not: it shares neither the traversal, the bounds, nor the
#   implementation language. Any invalid pruning bound in a kernel
#   would surface here as a p-value discrepancy. Discrepancies are
#   RELATIVE, |p_kernel - p_oracle| / p_oracle: an absolute check
#   cannot see a small p-value lost to cancellation (see
#   docs/small_p_cancellation_whitepaper_2026-11-18.md).
#
# STUDY B: how much the mode concentration actually buys.
#   An instrumented R traversal mirrors the compiled kernel
#   src/rx2_tree_memo.c: exact subtree extrema by dynamic
#   programming over (level, remaining budget), and the two-sided
#   stopping rule of Theorem 6 (scan outward from the peak of the
#   child maximum; stop at the first child whose maximum is at or
#   below the threshold; add the cut-off children's mass in closed
#   form without opening them). Two counts are recorded per table:
#     leaves: tables tested individually against the threshold
#             (children examined at the next-to-last level, the
#             one that fails the threshold included), divided by
#             the reference-set size. This is the reported
#             fraction; complete enumeration gives exactly 1.
#             It does not count the cut-off leaves whose masses
#             cut() sums one exp() at a time; the compiled kernel
#             likewise walks cut-off runs in tail_mass() when the
#             visited mass exceeds 0.99. It is a count of
#             threshold tests, not of all leaf arithmetic.
#   Reference sets above 2e5 tables are skipped (see run_design)
#   and so are tables with an empty column. Neither exclusion is
#   recorded here; verify_jcgs_exclusions.R replays the draws and
#   writes the counts to tas_pruning_exclusions.csv.
#     nodes:  bound evaluations at every level (the child at which
#             a scan stops included), divided by the number of
#             nodes of the complete tree below the root.
#   Two sampling designs are run. 'uniform' draws each y_i
#   uniformly on 0..rho, which makes the table uniform over its
#   reference set. 'null' keeps those margins and draws the observed
#   table from the null distribution by r2dtable(). The null tables
#   are drawn after all uniform tables, so the uniform tables are
#   the ones earlier versions of this study used.
#
# Usage:
#   Rscript analysis/scripts/tas_pruning_study.R
#
# Output: analysis/data/derived_data/tas_exactness.csv
#         analysis/data/derived_data/tas_pruning.csv

suppressMessages(pkgload::load_all(quiet = TRUE))

set.seed(20260804)

out_dir <- Sys.getenv("BENCH_OUT_DIR", "analysis/data/derived_data")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

TOL <- 3.45254e-7

# ---- shared quantities ----------------------------------------------

# log C(r, y) for the whole table, plus the constant log D.
setup <- function(dat) {
  r <- rowSums(dat)
  cc <- colSums(dat)
  n <- sum(r)
  list(r = r, cc = cc, n = n, m = length(r),
       logD = lgamma(cc[1] + 1) + lgamma(cc[2] + 1) - lgamma(n + 1))
}

log_choose <- function(r, y) lgamma(r + 1) - lgamma(y + 1) - lgamma(r - y + 1)

# P(y) on the log scale: log D + sum_i log C(r_i, y_i).
log_prob <- function(y, s) s$logD + sum(log_choose(s$r, y))

# ---- Study A: complete enumeration oracle ---------------------------

# Enumerate every y in T(r, c1) and accumulate the p-value directly
# from the definition. No pruning, no bounds, no shared code.
brute_force_p <- function(dat) {
  s <- setup(dat)
  target <- s$cc[1]
  lp_obs <- log_prob(dat[, 1], s)
  thresh <- lp_obs + log1p(TOL)

  total <- 0
  rec <- function(k, budget, acc_lp) {
    if (k > s$m) {
      if (budget == 0 && acc_lp <= thresh) total <<- total + exp(acc_lp)
      return(invisible(NULL))
    }
    lo <- max(0, budget - sum(s$r[k:s$m]) + s$r[k])
    hi <- min(s$r[k], budget)
    if (lo > hi) return(invisible(NULL))
    for (y in lo:hi)
      rec(k + 1L, budget - y, acc_lp + log_choose(s$r[k], y))
    invisible(NULL)
  }
  rec(1L, target, s$logD)
  min(1, total)
}

# Size of the reference set: number of feasible y vectors.
reference_size <- function(dat) {
  s <- setup(dat)
  cnt <- 0
  rec <- function(k, budget) {
    if (k > s$m) { if (budget == 0) cnt <<- cnt + 1; return(invisible(NULL)) }
    lo <- max(0, budget - sum(s$r[k:s$m]) + s$r[k])
    hi <- min(s$r[k], budget)
    if (lo > hi) return(invisible(NULL))
    for (y in lo:hi) rec(k + 1L, budget - y)
    invisible(NULL)
  }
  rec(1L, s$cc[1])
  cnt
}

# ---- Study B: exact subtree extrema by DP, and instrumented walk ----

# maxlp[[k]][a+1] = max over y_k..y_m with sum a of
#   sum_{i>=k} log C(r_i, y_i);  minlp likewise. -Inf / +Inf if the
# budget a is infeasible for the suffix.
suffix_extrema <- function(s) {
  m <- s$m; cap <- s$cc[1]
  maxlp <- vector("list", m + 1L)
  minlp <- vector("list", m + 1L)
  maxlp[[m + 1L]] <- c(0, rep(-Inf, cap))
  minlp[[m + 1L]] <- c(0, rep(Inf, cap))
  for (k in m:1) {
    mx <- rep(-Inf, cap + 1L); mn <- rep(Inf, cap + 1L)
    for (a in 0:cap) {
      hi <- min(s$r[k], a)
      if (hi < 0) next
      for (y in 0:hi) {
        lc <- log_choose(s$r[k], y)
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

# Number of nodes of the complete tree below the root: every
# feasible partial assignment of rows 1..k, k = 1..m.
tree_nodes <- function(dat) {
  s <- setup(dat)
  cnt <- 0
  rec <- function(k, budget) {
    if (k > s$m) return(invisible(NULL))
    lo <- max(0, budget - sum(s$r[k:s$m]) + s$r[k])
    hi <- min(s$r[k], budget)
    if (lo > hi) return(invisible(NULL))
    for (y in lo:hi) {
      cnt <<- cnt + 1
      rec(k + 1L, budget - y)
    }
    invisible(NULL)
  }
  rec(1L, s$cc[1])
  cnt
}

# Stopping-rule traversal with exact extrema, mirroring
# src/rx2_tree_memo.c. Returns the p-value and both counts.
pruned_walk <- function(dat) {
  s <- setup(dat)
  ex <- suffix_extrema(s)
  lp_obs <- log_prob(dat[, 1], s)
  thresh <- lp_obs + log1p(TOL)
  suf <- rev(cumsum(rev(s$r)))           # suf[k] = sum_{i >= k} r_i
  suf <- c(suf, 0)

  nodes <- 0
  leaves <- 0
  total <- 0

  # Log mass of the subtree below child y of a level-k node.
  child_mass_lp <- function(k, budget, acc_lp, y) {
    acc_lp + log_choose(s$r[k], y) + log_choose(suf[k + 1L], budget - y)
  }

  # Level k node: rows 1..k-1 placed, budget left for rows k..m.
  rec <- function(k, budget, acc_lp) {
    lo <- max(0, budget - suf[k + 1L])
    hi <- min(s$r[k], budget)
    ys <- lo:hi
    fmax <- acc_lp + log_choose(s$r[k], ys) +
      ex$max[[k + 1L]][budget - ys + 1L]
    pk <- which.max(fmax)
    if (fmax[pk] <= thresh) {             # every completion in S
      total <<- total + sum(exp(child_mass_lp(k, budget, acc_lp, ys)))
      return(invisible(NULL))
    }
    examine <- function(j) {
      y <- ys[j]
      nodes <<- nodes + 1
      if (k == s$m - 1L) leaves <<- leaves + 1
      if (fmax[j] <= thresh) return(FALSE)  # stop: rest of run in S
      lp <- acc_lp + log_choose(s$r[k], y)
      if (lp + ex$min[[k + 1L]][budget - y + 1L] > thresh)
        return(TRUE)                      # whole subtree in U
      rec(k + 1L, budget - y, lp)
      TRUE
    }
    cut <- function(js) {
      total <<- total +
        sum(exp(child_mass_lp(k, budget, acc_lp, ys[js])))
    }
    examine(pk)
    for (dir in c(1L, -1L)) {
      j <- pk + dir
      while (j >= 1L && j <= length(ys)) {
        if (!examine(j)) {
          cut(if (dir > 0) j:length(ys) else 1:j)
          break
        }
        j <- j + dir
      }
    }
    invisible(NULL)
  }

  if (s$m == 1L) return(list(p = 1, nodes = 0, leaves = 1))
  rec(1L, s$cc[1], s$logD)
  list(p = min(1, total), nodes = nodes, leaves = leaves)
}

rand_equal <- function(m, rho) {
  R <- rep(rho, m)
  y <- vapply(R, function(ri) sample.int(ri + 1L, 1L) - 1L, integer(1))
  cbind(y, R - y)
}

# ---- Study A ---------------------------------------------------------

cat("Study A: exactness against complete enumeration ...\n")
rowsA <- list()
for (m in 2:5) {
  for (i in 1:25) {
    rho <- sample(2:6, 1)
    dat <- rand_equal(m, rho)
    if (any(colSums(dat) == 0)) next
    p_bf <- brute_force_p(dat)
    rowsA[[length(rowsA) + 1L]] <- data.frame(
      m = m, rho = rho, ref_size = reference_size(dat),
      p_oracle = p_bf,
      d_tree_memo_c = abs(tree_memo_c(dat)$p.value - p_bf) / p_bf,
      d_tree_dp_cpp = abs(tree_dp_cpp(dat)$p.value - p_bf) / p_bf,
      d_net_dp_cpp  = abs(net_dp_cpp(dat)$p.value  - p_bf) / p_bf,
      d_net_sweep_cpp = abs(net_sweep_cpp(dat)$p.value - p_bf) / p_bf,
      d_fisher      = abs(fisher.test(dat)$p.value - p_bf) / p_bf
    )
  }
}
# Strongly significant tables, deterministic so that the random
# stream (and with it every table of Study B) is unchanged. Random
# equal-margin draws rarely go below p = 1e-4, which is not where a
# cancellation defect shows.
for (m in 2:5) {
  for (rho in c(8, 12, 20)) {
    top <- seq_len(m) <= ceiling(m / 2)
    y <- ifelse(top, rho - (seq_len(m) %% 2), seq_len(m) %% 2)
    dat <- cbind(y, rho - y)
    if (any(colSums(dat) == 0)) next
    p_bf <- brute_force_p(dat)
    rowsA[[length(rowsA) + 1L]] <- data.frame(
      m = m, rho = rho, ref_size = reference_size(dat),
      p_oracle = p_bf,
      d_tree_memo_c = abs(tree_memo_c(dat)$p.value - p_bf) / p_bf,
      d_tree_dp_cpp = abs(tree_dp_cpp(dat)$p.value - p_bf) / p_bf,
      d_net_dp_cpp  = abs(net_dp_cpp(dat)$p.value  - p_bf) / p_bf,
      d_net_sweep_cpp = abs(net_sweep_cpp(dat)$p.value - p_bf) / p_bf,
      d_fisher      = abs(fisher.test(dat)$p.value - p_bf) / p_bf
    )
  }
}
exact <- do.call(rbind, rowsA)
write.csv(exact, file.path(out_dir, "tas_exactness.csv"), row.names = FALSE)

dcols <- grep("^d_", names(exact))
cat(sprintf("  %d tables; max relative |kernel - brute force| by engine:\n",
            nrow(exact)))
for (cn in names(exact)[dcols])
  cat(sprintf("    %-14s %.3e\n", sub("^d_", "", cn), max(exact[[cn]])))

# ---- Study B ---------------------------------------------------------

cat("\nStudy B: nodes visited against reference-set size ...\n")
# Replicated over independently drawn tables per (m, rho) cell: the
# fraction visited depends strongly on where the observed table sits
# relative to the mode, so a single draw per cell would confound the
# margin effect with that variation.
N_REP <- 40L
ms <- 3:7
rhos <- c(2, 3, 4, 5, 8)

# Uniform tables first, in the order earlier versions drew them.
draws <- list()
for (m in ms) for (rho in rhos) for (rep in seq_len(N_REP)) {
  dat <- rand_equal(m, rho)
  draws[[length(draws) + 1L]] <- list(m = m, rho = rho, dat = dat)
}
# Null tables: same margins, observed table from r2dtable().
null_draws <- lapply(draws, function(d) {
  if (any(colSums(d$dat) == 0)) return(d)
  d$dat <- r2dtable(1, rowSums(d$dat), colSums(d$dat))[[1]]
  d
})

run_design <- function(dl, design) {
  rows <- list()
  for (d in dl) {
    dat <- d$dat
    if (any(colSums(dat) == 0)) next
    sz <- reference_size(dat)
    if (sz > 2e5) next                    # keep enumeration tractable
    w <- pruned_walk(dat)
    p_bf <- brute_force_p(dat)
    stopifnot(abs(w$p - p_bf) <= 1e-9 * p_bf)
    rows[[length(rows) + 1L]] <- data.frame(
      design = design, m = d$m, rho = d$rho, p = p_bf,
      ref_size = sz, tree_nodes = tree_nodes(dat),
      leaves = w$leaves, nodes = w$nodes
    )
  }
  do.call(rbind, rows)
}
tabB <- rbind(run_design(draws, 'uniform'), run_design(null_draws, 'null'))
tabB$frac <- tabB$leaves / tabB$ref_size
tabB$frac_nodes <- tabB$nodes / tabB$tree_nodes
stopifnot(all(tabB$frac <= 1), all(tabB$frac_nodes <= 1))
write.csv(tabB, file.path(out_dir, "tas_pruning_tables.csv"),
          row.names = FALSE)

rowsB <- list()
for (g in split(tabB, list(tabB$design, tabB$m, tabB$rho), drop = TRUE)) {
  fr <- g$frac
  rowsB[[length(rowsB) + 1L]] <- data.frame(
    design = g$design[1], m = g$m[1], rho = g$rho[1],
    n_tables = nrow(g),
    ref_size_median = stats::median(g$ref_size),
    frac_q1 = unname(stats::quantile(fr, 0.25)),
    frac_median = stats::median(fr),
    frac_q3 = unname(stats::quantile(fr, 0.75)),
    frac_min = min(fr), frac_max = max(fr),
    frac_nodes_median = stats::median(g$frac_nodes)
  )
}
prune <- do.call(rbind, rowsB)
write.csv(prune, file.path(out_dir, "tas_pruning.csv"), row.names = FALSE)

prune <- prune[order(prune$design, prune$m, prune$rho), ]
for (dg in c("uniform", "null")) {
  pd <- prune[prune$design == dg, ]
  cat(sprintf("\n  design %s: %d cells, %d tables\n", dg, nrow(pd),
              sum(pd$n_tables)))
  disp <- pd[, c("m", "rho", "n_tables", "ref_size_median",
                 "frac_q1", "frac_median", "frac_q3", "frac_nodes_median")]
  disp[, 5:8] <- round(disp[, 5:8], 3)
  print(disp, row.names = FALSE)
  cat(sprintf("  pooled median of cell medians: %.3f (nodes %.3f)\n",
              stats::median(pd$frac_median),
              stats::median(pd$frac_nodes_median)))
  cat(sprintf("  cell medians range %.3f to %.3f\n",
              min(pd$frac_median), max(pd$frac_median)))
  tb <- tabB[tabB$design == dg, ]
  band <- cut(tb$p, c(0, 0.001, 0.01, 0.1, 0.5, 1), include.lowest = TRUE)
  cat("  median fraction by observed p-value band:\n")
  print(round(tapply(tb$frac, band, stats::median), 3))
}
cat(sprintf(paste("\nWrote tas_exactness.csv, tas_pruning.csv and",
                  "tas_pruning_tables.csv to %s\n"), out_dir))

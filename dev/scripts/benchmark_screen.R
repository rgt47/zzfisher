# benchmark_screen.R
#
# High-throughput workload demonstration for the manuscript.
#
# The per-call saving of the tree kernel over fisher.test() is on the
# order of tens of microseconds, which is immaterial for a single
# test. The manuscript's claim is that it compounds in screening
# settings where the test is applied to very many small sparse
# tables. This driver measures that directly instead of asserting it.
#
# Workload: a genotype-association screen. For each variant, a
# 3 x 2 table cross-classifies genotype (homozygous reference,
# heterozygous, homozygous variant) against case/control status.
# Minor allele frequencies are drawn from a Beta distribution
# concentrated on rare variants, so the resulting tables are sparse
# in exactly the regime the manuscript characterizes: this is a
# SIMULATED workload built from a realistic allele-frequency model,
# not a real genotype dataset, and the manuscript labels it as such.
#
# Reported: measured wall-clock time to complete the screen for each
# engine, agreement of p-values, the number of variants on which
# fisher.test() fails at its default workspace, and two projections
# obtained by scaling the MEASURED per-test cost linearly: a
# genome-scale screen, and a permutation pass over such a screen.
# The projections assume the per-test cost is constant across the
# larger workload, which holds for this embarrassingly parallel loop
# but is an extrapolation, not a measurement, and is labeled as such
# in the manuscript.
#
# Usage:
#   Rscript analysis/scripts/benchmark_screen.R
#
# Output: analysis/data/derived_data/manuscript_screen.csv

suppressMessages(pkgload::load_all(quiet = TRUE))

set.seed(20260803)

out_dir <- "analysis/data/derived_data"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ---- workload parameters -------------------------------------------

n_variants <- 200000L     # variants generated for the screen
n_case <- 25L             # cases genotyped per variant
n_ctrl <- 25L             # controls genotyped per variant
genome_scale <- 1e6       # variants in a projected genome-wide screen
n_perm <- 1000L           # permutations in a projected permutation pass

# Rare-variant MAF model: Beta(0.3, 12) puts most mass below 0.05,
# mimicking the site-frequency spectrum of a rare-variant panel.
maf <- rbeta(n_variants, 0.3, 12)

# Hardy-Weinberg genotype probabilities from each MAF.
genotype_table <- function(p, n1, n2) {
  probs <- c((1 - p)^2, 2 * p * (1 - p), p^2)
  g_case <- rmultinom(1, n1, probs)
  g_ctrl <- rmultinom(1, n2, probs)
  cbind(as.integer(g_case), as.integer(g_ctrl))
}

tabs <- lapply(maf, genotype_table, n1 = n_case, n2 = n_ctrl)

# As in a real screen, genotype classes observed in neither group are
# dropped rather than the variant, so a variant with no homozygous
# carriers is tested as a 2 x 2 table. A variant is retained when at
# least two genotype classes remain and both groups are non-empty.
tabs <- lapply(tabs, function(tt) tt[rowSums(tt) > 0, , drop = FALSE])
keep <- vapply(tabs, function(tt)
  nrow(tt) >= 2L && all(colSums(tt) > 0), logical(1))
tabs <- tabs[keep]
n_tested <- length(tabs)

n_rows <- vapply(tabs, nrow, integer(1))
cat(sprintf("Screen: %d variants retained of %d generated\n",
            n_tested, n_variants))
cat(sprintf("Shape mix: %d are 3 x 2, %d are 2 x 2\n",
            sum(n_rows == 3L), sum(n_rows == 2L)))
cat(sprintf("Median row margin %.1f; median smallest row margin %.1f\n",
            median(vapply(tabs, function(tt) median(rowSums(tt)), numeric(1))),
            median(vapply(tabs, function(tt) min(rowSums(tt)), numeric(1)))))

# ---- timed screens --------------------------------------------------

run_screen <- function(f) {
  n_fail <- 0L
  p <- numeric(length(tabs))
  t0 <- proc.time()[["elapsed"]]
  for (i in seq_along(tabs)) {
    val <- tryCatch(f(tabs[[i]]), error = function(e) NA_real_)
    if (is.na(val)) n_fail <- n_fail + 1L
    p[i] <- val
  }
  t1 <- proc.time()[["elapsed"]]
  list(seconds = t1 - t0, p = p, n_fail = n_fail)
}

cat("Timing tree_memo_c ...\n")
tree <- run_screen(function(tt) tree_memo_c(tt)$p.value)
cat("Timing fisher.test ...\n")
fish <- run_screen(function(tt) fisher.test(tt)$p.value)

# ---- agreement ------------------------------------------------------

ok <- !is.na(tree$p) & !is.na(fish$p)
max_diff <- max(abs(tree$p[ok] - fish$p[ok]))

screen <- data.frame(
  n_variants = n_tested,
  n_3x2 = sum(n_rows == 3L),
  n_2x2 = sum(n_rows == 2L),
  n_case = n_case,
  n_ctrl = n_ctrl,
  tree_seconds = tree$seconds,
  fisher_seconds = fish$seconds,
  speedup = fish$seconds / tree$seconds,
  tree_us_per_test = 1e6 * tree$seconds / n_tested,
  fisher_us_per_test = 1e6 * fish$seconds / n_tested,
  tree_fail = tree$n_fail,
  fisher_fail = fish$n_fail,
  max_abs_diff = max_diff,
  genome_scale = genome_scale,
  tree_min_genome = genome_scale * tree$seconds / n_tested / 60,
  fisher_min_genome = genome_scale * fish$seconds / n_tested / 60,
  n_perm = n_perm,
  tree_hours_perm = n_perm * genome_scale * tree$seconds / n_tested / 3600,
  fisher_hours_perm = n_perm * genome_scale * fish$seconds / n_tested / 3600
)

stopifnot(nrow(screen) == 1L, screen$n_variants > 0)

write.csv(screen, file.path(out_dir, "manuscript_screen.csv"),
          row.names = FALSE)

cat("\n================ SCREEN SUMMARY ================\n")
print(t(screen))
cat(sprintf("\nWrote manuscript_screen.csv to %s\n", out_dir))

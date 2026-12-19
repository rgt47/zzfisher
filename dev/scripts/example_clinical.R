# example_clinical.R
#
# Real-data example for the manuscript: dose level by dose-limiting
# toxicity (DLT) in the STAR-64 first-in-human phase I trial of
# 64Cu-ATSM radioligand therapy in malignant brain tumors.
#
# Source: Kurihara H, Narita Y, Ito K, et al. First-in-human phase I
# study of hypoxia-targeting 64Cu-ATSM radioligand therapy in
# patients with malignant brain tumors (STAR-64). ESMO Open.
# 2026;11(8):108249. doi:10.1016/j.esmoop.2026.108249
# PMID 42431136; PMCID PMC13377161. Open access, CC BY-NC-ND 4.0.
#
# PROVENANCE OF THE COUNTS. The paper reports the table in prose, not
# as a printed cross-tabulation. Two statements in the Results
# section supply it:
#
#   Cohort sizes ("Patients"): 18 patients received 64Cu-ATSM in dose
#   exploration, level 1 30 MBq/kg (n = 3); level 2 60 MBq/kg
#   (n = 6); level 3 99 MBq/kg (n = 6); level 4 150 MBq/kg (n = 3).
#
#   DLT counts ("Safety"): four patients experienced grade 3
#   lymphopenia as DLT; 1 at 60 MBq/kg, 1 at 99 MBq/kg, and 2 at
#   150 MBq/kg.
#
# Two entries are therefore DERIVED rather than quoted, and the
# manuscript says so:
#   (a) the zero DLTs at level 1, which follows by exhaustion because
#       the paper states there were exactly four DLTs and enumerates
#       all four at the three higher levels;
#   (b) the entire "no DLT" column, obtained as cohort size minus
#       DLT count in each row.
# Consistency checks: cohort sizes sum to 18, matching the stated
# analysis set, and 4/18 = 22.2%, matching the reported DLT rate.
#
# Usage:
#   Rscript analysis/scripts/example_clinical.R
#
# Output: analysis/data/derived_data/manuscript_example_clinical.csv

suppressMessages(pkgload::load_all(quiet = TRUE))

out_dir <- "analysis/data/derived_data"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

dose_label <- c("30 MBq/kg", "60 MBq/kg", "99 MBq/kg", "150 MBq/kg")
dlt <- c(0L, 1L, 1L, 2L)          # (a) level-1 zero derived, see above
cohort <- c(3L, 6L, 6L, 3L)       # quoted
no_dlt <- cohort - dlt            # (b) derived

star64 <- cbind(dlt = dlt, no_dlt = no_dlt)
rownames(star64) <- dose_label

stopifnot(sum(cohort) == 18L, sum(dlt) == 4L,
          abs(sum(dlt) / sum(cohort) - 0.222) < 0.001)

cat("STAR-64 dose level by DLT status:\n")
print(star64)
cat(sprintf("\nTable: %d x %d; row margins %s; total %d\n",
            nrow(star64), ncol(star64),
            paste(rowSums(star64), collapse = ", "), sum(star64)))

# Expected cell counts, to document why an exact test is required.
expected <- outer(rowSums(star64), colSums(star64)) / sum(star64)
cat(sprintf("Cells with expected count below 5: %d of %d\n",
            sum(expected < 5), length(expected)))
cat(sprintf("Smallest expected count: %.2f\n", min(expected)))

engines <- list(
  fisher.test = function(d) fisher.test(d)$p.value,
  tree_memo_c = function(d) tree_memo_c(d)$p.value,
  tree_dp_cpp = function(d) tree_dp_cpp(d)$p.value,
  net_dp_cpp = function(d) net_dp_cpp(d)$p.value
)

pvals <- vapply(engines, function(f) f(star64), numeric(1))
chisq_p <- suppressWarnings(chisq.test(star64)$p.value)

res <- data.frame(
  engine = c(names(pvals), "chisq.test"),
  p_value = c(unname(pvals), chisq_p),
  row.names = NULL
)

# The exact engines must agree with each other to machine precision.
stopifnot(max(abs(pvals - pvals[["fisher.test"]])) < 1e-12)

example <- data.frame(
  dose = dose_label,
  dlt = dlt,
  no_dlt = no_dlt,
  cohort = cohort
)
example_out <- list(table = example, tests = res)

write.csv(example, file.path(out_dir, "manuscript_example_clinical.csv"),
          row.names = FALSE)
write.csv(res, file.path(out_dir, "manuscript_example_clinical_tests.csv"),
          row.names = FALSE)

cat("\nTest results:\n")
print(res, row.names = FALSE)
cat(sprintf("\nWrote manuscript_example_clinical*.csv to %s\n", out_dir))

# benchmark_published_tables.R
#
# Times the three exact m x 2 routines on the two-column tables
# published as worked examples or benchmark problems in the
# literature, transcribed in
#   published_two_column_tables.csv
# (path in ZZFISHER_PUBLISHED; the file is not part of this package)
# (cell counts in printed order, with page references). Rows
# without cells, and rows that repeat another source's cells
# (Pagano and Halvorsen 1981, Table 3, which reprints Mehta and
# Patel 1980), are skipped.
#
# Routines: ZZFISHER_TREE (tree), .rx2_net_sweep_cpp (network
# specialization), and FEXACT through the .Call that
# stats::fisher.test issues. FEXACT is first run at R's default
# workspace (2e5); if it fails, the failure is recorded and it is
# timed at the smallest of 2e6, 2e7, 2e8 that succeeds.
#
# Timing protocol: rx2_bench_protocol.R. The forked child below
# only decides, untimed, whether the tree finishes within the
# budget. Revised 2026-11-19: a tree run longer than 10 s was
# previously timed by the elapsed time of that forked probe; it is
# now timed once on its own. Revised 2026-11-25: all timings run in
# the protocol's worker process, which never forks, and the routines
# of a table are interleaved in one call (bench_set); until then
# they were timed one after another in the parent, after the fork.
# BENCH_SMOKE=1 keeps only the tables with at most four rows.
#
# Usage (from the package root, on an idle machine):
#   R CMD INSTALL --preclean --no-docs --library=<libdir> .
#   ZZFISHER_LIB=<libdir> Rscript \
#     dev/scripts/benchmark_published_tables.R
#
# Output (in ZZFISHER_BENCH_OUT, default dev/scripts/results):
#   published_tables_timing.csv
#   published_tables_timing_session.txt

here <- dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(here, "rx2_bench_protocol.R"))
write_session("published_tables_timing_session.txt")
ns <- asNamespace("zzfisher")
tree <- tree_kernel
sweep <- get(".rx2_net_sweep_cpp", ns)
C_Fexact <- stats:::C_Fexact
fexact <- function(x, ws) .Call(C_Fexact, x, c(-1, 100, 0), ws, 30L)

pub_file <- Sys.getenv("ZZFISHER_PUBLISHED")
if (!file.exists(pub_file)) {
  stop("Set ZZFISHER_PUBLISHED to published_two_column_tables.csv")
}
pub <- read.csv(pub_file,
                colClasses = c(p_published = "character"))
pub <- pub[nzchar(pub$row1) & !grepl("^ph81_t3_", pub$label), ]
if (bench_smoke) {
  pub <- pub[lengths(strsplit(pub$row1, " ")) <= 4, ]
}

# Runs f() in a forked child and returns its value, or NULL if it
# has not finished within budget_s seconds (the child is killed).
with_budget <- function(f, budget_s) {
  job <- parallel::mcparallel(f())
  res <- parallel::mccollect(job, wait = FALSE, timeout = budget_s)
  if (is.null(res)) {
    tools::pskill(job$pid, tools::SIGKILL)
    suppressWarnings(try(parallel::mccollect(job), silent = TRUE))
    return(NULL)
  }
  res[[1]]
}
BUDGET_S <- 120

# Median times in seconds of the routines of one table. The sweep
# and FEXACT are interleaved, 51 replicates each. A tree that takes
# under 10 ms joins them; a slower one is timed on its own (11
# replicates, 3 above one second, 1 above ten). The closures are
# made here, with the arguments forced, so that they carry the table
# to the timing worker.
time_row <- function(x, xt, ws, tree_over, tree_single) {
  force(x)
  force(xt)
  force(ws)
  fs <- list(t_sweep = function() sweep(x))
  if (!is.na(ws)) fs$t_fexact <- function() fexact(xt, ws)
  f_tree <- function() tree(x)
  out <- c(t_tree = NA_real_, t_sweep = NA_real_, t_fexact = NA_real_)
  if (!tree_over) {
    t1 <- if (tree_single > 10) tree_single else bench_med(f_tree, 1L)
    if (t1 <= 0.01) {
      fs$t_tree <- f_tree
    } else {
      out[["t_tree"]] <- bench_med(f_tree,
        if (t1 > 10) 1L else if (t1 > 1) 3L else 11L)
    }
  }
  tm <- bench_set(fs, 51L)
  out[names(tm)] <- tm
  out
}

rows <- list()
for (i in seq_len(nrow(pub))) {
  r1 <- as.integer(strsplit(pub$row1[i], " ")[[1]])
  r2 <- as.integer(strsplit(pub$row2[i], " ")[[1]])
  x <- cbind(r1, r2)
  xt <- t(x)                       # FEXACT takes either orientation
  storage.mode(xt) <- "integer"
  ws_default_ok <- !inherits(try(fexact(xt, 2e5), silent = TRUE),
                             "try-error")
  ws <- 2e5
  if (!ws_default_ok) {
    for (w in c(2e6, 2e7, 2e8)) {
      if (!inherits(try(fexact(xt, w), silent = TRUE), "try-error")) {
        ws <- w
        break
      }
      ws <- NA
    }
  }
  # One untimed call per routine under a budget. A routine that
  # exceeds it is reported as such (time recorded as NA, with the
  # budget in the over_budget column) rather than timed.
  t0 <- proc.time()[["elapsed"]]
  p_tree <- with_budget(function() tree(x), BUDGET_S)
  tree_single <- proc.time()[["elapsed"]] - t0
  p_sweep <- sweep(x)
  p_fx <- if (is.na(ws)) NA_real_ else fexact(xt, ws)
  tree_over <- is.null(p_tree)
  if (tree_over) p_tree <- NA_real_
  tm <- time_row(x, xt, ws, tree_over, tree_single)
  rows[[length(rows) + 1L]] <- data.frame(
    label = pub$label[i], source = pub$source[i],
    printed_ref = pub$printed_ref[i], m = nrow(x), n = sum(x),
    c1 = min(colSums(x)), p_published = pub$p_published[i],
    p_tree = p_tree, p_sweep = p_sweep, p_fexact = p_fx,
    fexact_default_ok = ws_default_ok, fexact_workspace = ws,
    tree_over_budget = tree_over, budget_s = BUDGET_S,
    t_tree = tm[["t_tree"]], t_sweep = tm[["t_sweep"]],
    t_fexact = tm[["t_fexact"]],
    r_version = paste(R.version$major, R.version$minor, sep = "."),
    platform = R.version$platform
  )
  cat(sprintf("%-14s m=%2d n=%4d done\n", pub$label[i], nrow(x), sum(x)))
}
res <- do.call(rbind, rows)
ok <- !is.na(res$p_tree)
stopifnot(all(abs(res$p_tree[ok] - res$p_sweep[ok]) <=
                1e-9 * res$p_sweep[ok]))
write.csv(res, file.path(out_dir, "published_tables_timing.csv"),
          row.names = FALSE)
cat("Wrote", nrow(res), "rows\n")

# benchmark_rx2_short.R
#
# Short comparison for m x 2 tables: fisher.test, the R program
# net_scan (dev/R), and the compiled FEXACT and net_sweep routines.
# Five sets of tables:
#   grid       similar row totals, 100 tables per configuration
#              (BENCH_N changes the number)
#   uneven     row totals drawn on a log scale, so very different
#   published  tables printed in the literature (ZZFISHER_PUBLISHED)
#   failing    the tables of benchmark_workspace_fallback.R on which
#              FEXACT fails at the default workspace, solved here at
#              the smallest workspace that succeeds
#   wide       published tables with more than 12 rows, net_sweep only
# The routines of a table are interleaved in one timing call, in a
# process that never forks. A second output compares net_sweep and
# net_scan with p-values from integer arithmetic (exact_rx2.txt).
#
# Usage, on an idle machine:
#   R CMD INSTALL --preclean --no-docs --library=<libdir> .
#   ZZFISHER_LIB=<libdir> ZZFISHER_PUBLISHED=<csv> \
#     env -u MallocSpaceEfficient Rscript dev/scripts/benchmark_rx2_short.R
# Output, in ZZFISHER_BENCH_OUT: rx2_short_timing.csv,
#   rx2_short_accuracy.csv, rx2_short_session.txt

here <- dirname(normalizePath(sub('^--file=', '',
  grep('^--file=', commandArgs(FALSE), value = TRUE))))
root <- file.path(here, '..', '..')
lib <- Sys.getenv('ZZFISHER_LIB')
if (nzchar(lib)) .libPaths(c(lib, .libPaths()))
out <- Sys.getenv('ZZFISHER_BENCH_OUT', file.path(here, 'results'))
suppressMessages({
  library(zzfisher)
  library(microbenchmark)
})
source(file.path(root, 'dev', 'R', 'net_scan.R'))
net_sweep <- getFromNamespace('.rx2_net_sweep_cpp', 'zzfisher')
fexact <- function(x, ws = 200000L) {
  .Call(stats:::C_Fexact, x, c(-1, 100, 0), ws, 30L)
}
load_now <- function() {
  if (file.exists('/proc/loadavg')) return(readLines('/proc/loadavg'))
  sub('.*averages?: *', '', system('uptime', intern = TRUE))
}
load_start <- load_now()
n_per <- as.integer(Sys.getenv('BENCH_N', '100'))

draw <- function(r) {
  repeat {
    y <- rbinom(length(r), r, runif(1, 0.2, 0.5))
    if (sum(y) > 0 && sum(y) < sum(r)) break
  }
  x <- cbind(y, r - y, deparse.level = 0)
  storage.mode(x) <- 'integer'
  x
}

# Median microseconds. net_scan is slower and gets fewer replicates.
time_table <- function(x, users, ws = 200000L) {
  p <- net_sweep(x)
  pf <- tryCatch(fexact(x, ws), error = function(e) NA_real_)
  res <- c(fexact = NA, net_sweep = NA, fisher_test = NA, net_scan = NA)
  if (!is.na(pf)) {
    b <- if (users) {
      microbenchmark(fexact = fexact(x, ws), net_sweep = net_sweep(x),
        fisher_test = fisher.test(x), times = 41)
    } else {
      microbenchmark(fexact = fexact(x, ws), net_sweep = net_sweep(x),
        times = 41)
    }
    med <- tapply(b$time, b$expr, median) / 1000
    res[names(med)] <- med
  } else {
    res['net_sweep'] <- median(microbenchmark(net_sweep(x),
      times = 11)$time) / 1000
  }
  if (users) {
    res['net_scan'] <- median(microbenchmark(net_scan(x), times = 5)$time) /
      1000
    stopifnot(abs(net_scan(x) / p - 1) < 1e-8)
  }
  if (!is.na(pf)) stopifnot(abs(pf / p - 1) < 1e-6)
  data.frame(m = nrow(x), n = sum(x), y = paste(x[, 1], collapse = ' '),
    r = paste(rowSums(x), collapse = ' '), p = p, p_fexact = pf,
    workspace = ws, t(res))
}

rows <- list()
add <- function(set, label, size, d) {
  rows[[length(rows) + 1]] <<- cbind(set = set, label = label, size = size, d)
}

grid <- rbind(
  data.frame(m = 3, size = c(10, 100, 1000)),
  data.frame(m = 4, size = c(10, 100, 300)),
  data.frame(m = 6, size = c(10, 20, 50)),
  data.frame(m = 8, size = c(5, 10, 20)))
# All tables are drawn before any timing, because microbenchmark also
# uses the random number generator.
set.seed(20261224)
grid_x <- lapply(grid$size, function(s) NULL)
for (i in seq_len(nrow(grid))) {
  s <- grid$size[i]
  grid_x[[i]] <- lapply(seq_len(n_per), function(j) {
    draw(sample(ceiling(0.7 * s):floor(1.3 * s), grid$m[i], TRUE))
  })
}

# Not the tables that net_sweep was tuned on (seed 20261225).
set.seed(20261226)
top <- c('3' = 1000, '4' = 300, '5' = 100, '6' = 50)
uneven_x <- lapply(1:1000, function(j) {
  m <- sample(3:6, 1)
  draw(round(exp(runif(m, 0, log(top[[as.character(m)]])))))
})

# The draws of benchmark_workspace_fallback.R, with its seed.
set.seed(20260802)
fallback_x <- list()
for (m in 2:7) for (i in 1:200) {
  r <- sample(2:30, m, replace = TRUE)
  y <- vapply(r, function(ri) sample.int(ri + 1L, 1L) - 1L, integer(1))
  x <- cbind(y, r - y, deparse.level = 0)
  if (all(colSums(x) > 0)) fallback_x[[length(fallback_x) + 1]] <- x
}

for (i in seq_len(nrow(grid))) for (j in seq_len(n_per)) {
  add('grid', paste(grid$m[i], grid$size[i], j), grid$size[i],
    time_table(grid_x[[i]][[j]], TRUE))
}
for (j in seq_along(uneven_x)) {
  add('uneven', j, NA, time_table(uneven_x[[j]], FALSE))
}

ws_grid <- as.integer(c(2e5, 4e5, 1e6, 2e6, 5e6, 1e7, 2e7, 5e7, 1e8, 2e8))
solves <- function(x, ws) {
  tryCatch({
    fexact(x, ws)
    TRUE
  }, error = function(e) FALSE)
}
for (j in seq_along(fallback_x)) {
  x <- fallback_x[[j]]
  if (solves(x, ws_grid[1])) next
  ws <- Find(function(w) solves(x, w), ws_grid)
  if (is.null(ws)) stop('no workspace solves table ', j)
  add('failing', j, NA, time_table(x, FALSE, ws))
}

pub_file <- Sys.getenv('ZZFISHER_PUBLISHED')
if (file.exists(pub_file)) {
  pub <- read.csv(pub_file, colClasses = c(p_published = 'character'))
  pub <- pub[nzchar(pub$row1) & !grepl('^ph81_t3_', pub$label), ]
  g <- function(s) as.integer(strsplit(trimws(s), ' +')[[1]])
  for (i in seq_len(nrow(pub))) {
    x <- cbind(g(pub$row1[i]), g(pub$row2[i]))
    if (nrow(x) > 12) {
      p <- net_sweep(x)
      us <- median(replicate(3, system.time(net_sweep(x))[['elapsed']])) * 1e6
      add('wide', pub$label[i], NA, data.frame(m = nrow(x), n = sum(x),
        y = paste(x[, 1], collapse = ' '),
        r = paste(rowSums(x), collapse = ' '), p = p, p_fexact = NA,
        workspace = NA, fexact = NA, net_sweep = us, fisher_test = NA,
        net_scan = NA))
      next
    }
    d <- time_table(x, FALSE)
    if (is.na(d$fexact)) d <- time_table(x, FALSE, 20000000L)
    add('published', pub$label[i], NA, d)
  }
}
write.csv(do.call(rbind, rows), file.path(out, 'rx2_short_timing.csv'),
  row.names = FALSE)

d <- read.table(file.path(root, 'inst', 'tinytest', 'exact_rx2.txt'),
  colClasses = 'character', col.names = c('type', 'p', 'y', 'r'))
ints <- function(s) as.integer(strsplit(s, ',', fixed = TRUE)[[1]])
acc <- do.call(rbind, lapply(seq_len(nrow(d)), function(i) {
  y <- ints(d$y[i])
  x <- cbind(y, ints(d$r[i]) - y, deparse.level = 0)
  data.frame(type = d$type[i], m = nrow(x), n = sum(x),
    p_exact = as.numeric(d$p[i]), net_sweep = net_sweep(x),
    net_scan = net_scan(x),
    fexact = tryCatch(fexact(x, 2000000L), error = function(e) NA_real_))
}))
write.csv(acc, file.path(out, 'rx2_short_accuracy.csv'), row.names = FALSE)

# ZZFISHER_COMMIT names the commit where the source is not a checkout.
commit <- Sys.getenv('ZZFISHER_COMMIT')
if (!nzchar(commit)) {
  commit <- system2('git', c('-C', shQuote(root), 'rev-parse', '--short',
    'HEAD'), stdout = TRUE)
}
writeLines(c(format(Sys.time(), '%Y-%m-%d %H:%M %Z'),
  paste('zzfisher commit', commit),
  paste('load at start:', load_start), paste('load at end:', load_now()),
  capture.output(sessionInfo())),
  file.path(out, 'rx2_short_session.txt'))

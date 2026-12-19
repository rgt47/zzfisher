# Paper G, step 2: the package routine (net_g2_cpp and its kernel
# .rxc_net_g2_cpp, src/rxc_net_g2.cpp) against complete enumeration
# on larger reference sets than check_g2.R (which reached 4,617
# tables). Target: reference sets of about 10^4 to 10^6 tables.
#
# Two enumerators, each built separately by sourceCpp into its own
# environment, so neither shares compiled code with the package. Each
# visits every table with the observed margins and sums the
# probability of those with T = sum x log x >= T_obs - 1e-7.
#   .g2_enum_cpp (the prototype, rxc_net_g2.cpp): plain summation,
#     used to count the reference set; its sum drifts by up to about
#     3e-12 relative over 10^5 to 10^6 terms (found 2026-11-28);
#   enum_kahan (enum_g2_compensated.cpp): Neumaier-compensated
#     summation, the reference for the comparisons.
#
# Tables:
#   random: random margins and shapes (r2dtable), kept if the
#           reference set has 10^4 to 2 x 10^6 tables;
#   big:    the same, kept if it has 10^6 to 4 x 10^6 tables;
#   small_p: tables with strong association, for p-values well below
#           the usual range;
#   tied:   equal row (and column) margins, which exercise the
#           multiplicity counts.
# Each table is run in all eight settings of the three switches.
#
# usage (from the repository root):
#   Rscript analysis/scripts/g2_prototype/check_g2_large.R
# Output: analysis/data/derived_data/g2_prototype/check_g2_large.csv

pkgload::load_all('.', quiet = TRUE)
kern <- .rxc_net_g2_cpp
proto <- new.env()
Rcpp::sourceCpp('analysis/scripts/g2_prototype/rxc_net_g2.cpp',
  env = proto, cacheDir = file.path(tempdir(), 'g2enum'))
comp <- new.env()
Rcpp::sourceCpp('analysis/scripts/g2_prototype/enum_g2_compensated.cpp',
  env = comp, cacheDir = file.path(tempdir(), 'g2comp'))
out_dir <- 'analysis/data/derived_data/g2_prototype'

settings <- expand.grid(exact2 = c(TRUE, FALSE), finish = c(TRUE, FALSE),
  group = c(TRUE, FALSE))
as_int <- function(x) { storage.mode(x) <- 'integer'; x }
rel <- function(a, b) abs(a - b) / max(b, 1e-300)

check_one <- function(x, kind) {
  x <- as_int(x)
  t0 <- proc.time()[['elapsed']]
  en <- proto$.g2_enum_cpp(x, 'g2')
  t_enum <- proc.time()[['elapsed']] - t0
  pc <- comp$enum_kahan(x)
  pk <- net_g2_cpp(x)$p.value
  pg <- vapply(seq_len(nrow(settings)), function(s)
    kern(x, 'g2', settings$exact2[s], settings$finish[s], settings$group[s]),
    numeric(1))
  data.frame(kind = kind, m = nrow(x), k = ncol(x), n = sum(x),
    n_tables = en$n_tables, t_enum = t_enum, p_enum_plain = en$p,
    p_enum = pc, p_pkg = pk, rel_plain = rel(en$p, pc),
    rel_pkg = rel(pk, pc), rel_max_settings = max(rel(pg, pc)),
    cells = paste(x, collapse = ' '))
}

shapes <- data.frame(
  m = c(2, 2, 3, 3, 3, 3, 4, 4, 4, 5, 5, 6),
  k = c(8, 10, 4, 5, 6, 7, 4, 5, 6, 5, 6, 4),
  lo = c(30, 20, 25, 22, 18, 15, 18, 15, 13, 12, 10, 13),
  hi = c(60, 40, 60, 45, 34, 26, 34, 26, 22, 20, 16, 22))

set.seed(20261128)
rows <- list()
attempts <- 0
target <- 120
while (sum(vapply(rows, function(r) r$kind == 'random', logical(1))) <
       target && attempts < 2000) {
  attempts <- attempts + 1
  s <- shapes[sample(nrow(shapes), 1), ]
  n <- sample(s$lo:s$hi, 1)
  r <- as.integer(rmultinom(1, n, runif(s$m, 0.5, 1.5)))
  cm <- as.integer(rmultinom(1, n, runif(s$k, 0.5, 1.5)))
  if (any(r == 0) || any(cm == 0)) next
  x <- r2dtable(1, r, cm)[[1]]
  cnt <- proto$.g2_enum_cpp(x, 'g2')$n_tables
  if (cnt < 1e4 || cnt > 2e6) next
  rows[[length(rows) + 1]] <- check_one(x, 'random')
}

n_big <- 0
attempts <- 0
while (n_big < 20 && attempts < 3000) {
  attempts <- attempts + 1
  s <- shapes[sample(nrow(shapes), 1), ]
  n <- sample(round((s$lo + 2 * s$hi) / 3):s$hi, 1)
  r <- as.integer(rmultinom(1, n, runif(s$m, 0.7, 1.3)))
  cm <- as.integer(rmultinom(1, n, runif(s$k, 0.7, 1.3)))
  if (any(r == 0) || any(cm == 0)) next
  x <- r2dtable(1, r, cm)[[1]]
  cnt <- proto$.g2_enum_cpp(x, 'g2')$n_tables
  if (cnt < 1e6 || cnt > 4e6) next
  rows[[length(rows) + 1]] <- check_one(x, 'big')
  n_big <- n_big + 1
}

# Strong association: a random table with mass moved onto a diagonal
# band, giving small p.
for (i in 1:120) {
  s <- shapes[sample(nrow(shapes), 1), ]
  n <- sample(s$lo:s$hi, 1)
  x <- matrix(0L, s$m, s$k)
  for (u in seq_len(n)) {
    i1 <- sample(s$m, 1)
    j1 <- if (runif(1) < 0.8) ((i1 - 1) %% s$k) + 1 else sample(s$k, 1)
    x[i1, j1] <- x[i1, j1] + 1L
  }
  if (any(rowSums(x) == 0) || any(colSums(x) == 0)) next
  cnt <- proto$.g2_enum_cpp(x, 'g2')$n_tables
  if (cnt < 1e3 || cnt > 2e6) next
  rows[[length(rows) + 1]] <- check_one(x, 'small_p')
}

# Tied margins: equal row totals, and equal row and column totals.
for (i in 1:30) {
  m <- sample(3:5, 1)
  k <- sample(3:5, 1)
  each <- sample(3:6, 1)
  r <- rep(each, m)
  cm <- if (runif(1) < 0.5 && (m * each) %% k == 0) rep(m * each / k, k)
        else as.integer(rmultinom(1, m * each, rep(1, k)))
  if (any(cm == 0)) next
  x <- r2dtable(1, r, cm)[[1]]
  cnt <- proto$.g2_enum_cpp(x, 'g2')$n_tables
  if (cnt > 2e6) next
  rows[[length(rows) + 1]] <- check_one(x, 'tied')
}

res <- do.call(rbind, rows)
write.csv(res, file.path(out_dir, 'check_g2_large.csv'), row.names = FALSE)

cat('tables by kind:\n')
print(table(res$kind))
cat('reference set sizes: median',
  format(median(res$n_tables), big.mark = ','), ' max',
  format(max(res$n_tables), big.mark = ','), '\n')
cat('tables with at least 10^5 / 10^6 in the reference set:',
  sum(res$n_tables >= 1e5), '/', sum(res$n_tables >= 1e6), '\n')
cat('p range:', signif(range(res$p_enum), 3), '\n')
cat('plain vs compensated enumeration, max relative difference:',
  signif(max(res$rel_plain), 3), '\n')
cat('net_g2_cpp vs compensated enumeration, max relative difference:',
  signif(max(res$rel_pkg), 3), '\n')
cat('all 8 settings vs compensated enumeration, max relative difference:',
  signif(max(res$rel_max_settings), 3), '\n')
cat('by kind, max over 8 settings:\n')
print(signif(tapply(res$rel_max_settings, res$kind, max), 3))
print(head(res[order(-res$rel_max_settings),
  c('kind', 'm', 'k', 'n', 'n_tables', 'p_enum', 'rel_max_settings')], 5),
  digits = 4)

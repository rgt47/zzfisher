## Correctness of version 5 (.rxc_net_bound2_cpp) and of its four
## stage snapshots: p-values against fisher.test() on the profiling
## tables plus tied-margin and edge-case tables, and per-layer
## counters (states built and reached, classes after merging,
## classes carried) against version 4, which must agree exactly
## because version 5 changes no state, bound or classification.
## Stage 4 and the package build store no last-layer states, so the
## last layer is excluded from their counter comparison.
##
## usage: FISHER_O2_LIB=<lib> Rscript v5_check.R
## Output: analysis/data/derived_data/rxc_net_bound_profile/v5_check.csv
here <- dirname(normalizePath(sub('--file=', '',
  grep('--file=', commandArgs(FALSE), value = TRUE))))
out <- file.path(here, '..', '..', 'data', 'derived_data',
  'rxc_net_bound_profile')
dir.create(out, showWarnings = FALSE)
o2 <- Sys.getenv('FISHER_O2_LIB')
stopifnot(nzchar(o2))
ns <- asNamespace(loadNamespace('fisherexacttestrx2', lib.loc = o2))
Sys.setenv(PKG_CXXFLAGS = '-O2')
cache <- file.path(tempdir(), 'build')
for (f in c('v4_count.cpp', sprintf('v5_stage%d.cpp', 1:7)))
  Rcpp::sourceCpp(file.path(here, f), cacheDir = cache)
kern <- list(s1 = v5_s1, s2 = v5_s2, s3 = v5_s3, s4 = v5_s4,
  s5 = v5_s5, s6 = v5_s6, s7 = v5_s7, v5 = get('.rxc_net_bound2_cpp', ns))
v4 <- get('.rxc_net_bound_cpp', ns)
skip_last <- c(s1 = FALSE, s2 = FALSE, s3 = FALSE, s4 = TRUE,
  s5 = TRUE, s6 = TRUE, s7 = TRUE, v5 = TRUE)

source(file.path(here, 'tables.R'))
rand_tied <- function(m, c, rho) {
  y <- matrix(0L, m, c)
  for (i in 1:m) {
    draw <- sample.int(c, rho, replace = TRUE)
    for (j in 1:c) y[i, j] <- sum(draw == j)
  }
  y
}
set.seed(20261124)
tied <- list()
for (s in list(c(3, 3, 6), c(4, 3, 5), c(4, 4, 6), c(5, 5, 4),
  c(6, 5, 5), c(6, 6, 5), c(7, 5, 5), c(3, 6, 8))) for (k in 1:4)
  tied[[sprintf('tied_%dx%d_%d', s[1], s[2], k)]] <-
    rand_tied(s[1], s[2], s[3])
edge <- list(e_diag = diag(5L, 3), e_id4 = diag(1L, 4),
  e_const = matrix(2L, 4, 4),
  e_zero = matrix(c(3L, 0L, 2L, 0L, 0L, 0L, 1L, 0L, 4L), 3),
  e_wide = matrix(c(2L, 1L, 0L, 3L, 1L, 2L, 0L, 1L, 4L, 2L, 1L, 0L,
    1L, 2L), 2),
  e_zrow = rbind(c(1L, 2L, 3L), 0L, c(2L, 0L, 1L)),
  e_2x2 = matrix(c(3L, 1L, 1L, 3L), 2))
all <- c(tabs, tied, edge)
## Small p: relative error against version 4 (as in
## benchmark_rxc_net_bound.R) and against fisher.test().
small_p <- list(sp_diag8 = diag(8L, 3), sp_diag16 = diag(16L, 3),
  sp_diag20 = diag(20L, 3))

res <- list()
for (nm in names(all)) {
  x <- all[[nm]]; storage.mode(x) <- 'integer'
  ref <- fisher.test(x, workspace = 2e8)$p.value
  L4 <- v4_count(x, oracle = FALSE)$layers
  a <- unname(cbind(L4$built, L4$reached, L4$cls_post, L4$carry))
  row <- data.frame(table = nm, p_ref = ref, dev_v4 = abs(v4(x) - ref))
  for (k in names(kern)) {
    s <- kern[[k]](x, stats = TRUE)
    row[[paste0('dev_', k)]] <- abs(s$p - ref)
    same <- NA
    if (!is.null(s$layers)) {
      b <- unname(as.matrix(s$layers))
      aa <- a
      if (skip_last[[k]]) { aa <- a[-nrow(a), , drop = FALSE]
        b <- b[-nrow(b), , drop = FALSE] }
      same <- isTRUE(all.equal(aa, b, tolerance = 0))
    }
    row[[paste0('same_', k)]] <- same
  }
  res[[nm]] <- row
}
res <- do.call(rbind, res); rownames(res) <- NULL
write.csv(res, file.path(out, 'v5_check.csv'), row.names = FALSE)
dev <- res[grep('^dev_', names(res))]
cat(nrow(res), 'tables; max |p - fisher.test|:\n')
print(signif(sapply(dev, max), 3))
same <- res[grep('^same_', names(res))]
cat('tables with counters equal to version 4 (of those with layers):\n')
print(sapply(same, function(v) sprintf('%d / %d', sum(v, na.rm = TRUE),
  sum(!is.na(v)))))

rel <- do.call(rbind, lapply(names(small_p), function(nm) {
  x <- small_p[[nm]]
  p4 <- v4(x)
  data.frame(table = nm, p_v4 = p4,
    p_fisher = fisher.test(x, workspace = 2e8)$p.value,
    t(sapply(kern, function(k) abs(k(x) - p4) / p4)))
}))
write.csv(rel, file.path(out, 'v5_check_small_p.csv'), row.names = FALSE)
cat('\nsmall p: relative difference from version 4\n')
print(rel, digits = 3, row.names = FALSE)
stopifnot(all(unlist(same), na.rm = TRUE), max(unlist(dev)) < 1e-12,
  max(as.matrix(rel[names(kern)])) < 1e-10)

# Correctness checks for the G² prototype (rxc_net_g2.cpp).
#
# 1. stat = 'fisher' must match fisher.test (the class split into
#    statistic and weight must change nothing).
# 2. stat = 'g2' must match complete enumeration, for every setting
#    of the three switches.
# 3. The table sent to SAS on 2026-11-27 must give SAS's exact
#    LRCHI p-value, 0.00890775890776.
#
# Writes analysis/data/derived_data/g2_prototype/check_g2.csv.

here <- 'analysis/scripts/g2_prototype'
out_dir <- 'analysis/data/derived_data/g2_prototype'
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
Rcpp::sourceCpp(file.path(here, 'rxc_net_g2.cpp'))

settings <- expand.grid(exact2 = c(TRUE, FALSE), finish = c(TRUE, FALSE),
  group = c(TRUE, FALSE))

rtable <- function(m, k, n) {
  repeat {
    x <- matrix(rmultinom(1, n, rep(1, m * k)), m, k)
    if (all(rowSums(x) > 0) && all(colSums(x) > 0)) return(x)
  }
}

set.seed(20261127)
shapes <- data.frame(m = c(2, 2, 3, 3, 3, 4, 4, 5),
  k = c(3, 6, 3, 4, 5, 4, 5, 4), n = c(25, 18, 20, 18, 14, 14, 11, 12))
tabs <- list()
for (s in seq_len(nrow(shapes))) {
  for (rep in 1:25) {
    tabs[[length(tabs) + 1]] <- rtable(shapes$m[s], shapes$k[s],
      shapes$n[s])
  }
}
sas_tab <- matrix(c(2, 0, 3, 1, 4, 0, 0, 1, 5), 3, byrow = TRUE)
tabs[[length(tabs) + 1]] <- sas_tab
storage <- lapply(tabs, function(x) { storage.mode(x) <- 'integer'; x })

rel <- function(a, b) abs(a - b) / max(b, 1e-300)

rows <- lapply(seq_along(storage), function(t) {
  x <- storage[[t]]
  ft <- fisher.test(x, workspace = 2e8)$p.value
  fe <- .g2_enum_cpp(x, 'fisher')
  ge <- .g2_enum_cpp(x, 'g2')
  pf <- .rxc_net_g2_cpp(x, 'fisher')
  pg <- vapply(seq_len(nrow(settings)), function(s)
    .rxc_net_g2_cpp(x, 'g2', settings$exact2[s], settings$finish[s],
      settings$group[s]), numeric(1))
  data.frame(table = t, m = nrow(x), k = ncol(x), n = sum(x),
    n_tables = ge$n_tables, p_fisher = ft,
    rel_fisher_net = rel(pf, ft), rel_fisher_enum = rel(fe$p, ft),
    p_g2_enum = ge$p, rel_g2_max = max(rel(pg, ge$p)),
    rel_g2_v5 = rel(pg[1], ge$p), rel_g2_vt = rel(pg[nrow(settings)], ge$p),
    p_g2_net = pg[1])
})
res <- do.call(rbind, rows)
write.csv(res, file.path(out_dir, 'check_g2.csv'), row.names = FALSE)

cat('tables:', nrow(res), ' reference sets up to',
  format(max(res$n_tables), big.mark = ','), '\n')
cat('Fisher mode vs fisher.test, max rel:',
  signif(max(res$rel_fisher_net), 3), '\n')
cat('Fisher enumeration vs fisher.test, max rel:',
  signif(max(res$rel_fisher_enum), 3), '\n')
cat('G2 network vs enumeration, max rel over all 8 settings:',
  signif(max(res$rel_g2_max), 3), '\n')
cat('G2 p range:', signif(range(res$p_g2_enum), 3), '\n')
cat('SAS table: network', format(res$p_g2_net[nrow(res)], digits = 15),
  ' enumeration', format(res$p_g2_enum[nrow(res)], digits = 15),
  ' SAS 0.00890775890776\n')
stopifnot(max(res$rel_fisher_net) < 1e-10, max(res$rel_g2_max) < 1e-10)

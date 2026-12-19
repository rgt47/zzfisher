here <- 'analysis/scripts/rxc_tree_profile'
source(file.path(here, 'tables.R'))
for (f in c('rxc_plain', 'rxc_v1', 'rxc_v2')) Rcpp::sourceCpp(file.path(here, paste0(f, '.cpp')))
set.seed(1)
bad <- 0; worst <- 0
for (k in 1:600) {
  m <- sample(2:5, 1); c <- sample(2:5, 1); n <- sample(5:28, 1)
  d <- rand_rxc(m, c, n)
  if (any(rowSums(d) == 0) || any(colSums(d) == 0)) next
  ref <- fisher.test(d, workspace = 2e7)$p.value
  e <- c(abs(rxc_plain(d) - ref), abs(rxc_v1(d) - ref), abs(rxc_v2(d) - ref)) / ref
  worst <- pmax(worst, e)
  if (any(e > 1e-9)) { bad <- bad + 1; if (bad < 4) { print(d); print(e) } }
}
cat('bad', bad, ' worst rel err plain/v1/v2:', signif(worst, 3), '\n')
for (nm in c('mp1', 'mp2', 'mp3')) {
  d <- mp[[nm]]; ref <- fisher.test(d, workspace = 2e8)$p.value
  cat(nm, signif(c(rxc_v1(d) - ref, rxc_v2(d) - ref) / ref, 3), '\n')
}

here <- 'analysis/scripts/rxc_tree_profile'
source(file.path(here, 'tables.R'))
Rcpp::sourceCpp(file.path(here, 'rxc_count.cpp'))
nn <- function(d) { k <- rxc_count(d); sum(k$node) + k$leaf }
ord <- function(d, ro, co) d[order(rowSums(d), decreasing = ro), order(colSums(d), decreasing = co), drop = FALSE]
tabs <- c(mp[c('mp1', 'mp2', 'mp3')], rnd)
res <- lapply(names(tabs), function(nm) {
  d <- tabs[[nm]]; td <- t(d)
  v <- c(asis = nn(d),
    r_asc_c_asc = nn(ord(d, FALSE, FALSE)), r_asc_c_desc = nn(ord(d, FALSE, TRUE)),
    r_desc_c_asc = nn(ord(d, TRUE, FALSE)), r_desc_c_desc = nn(ord(d, TRUE, TRUE)),
    t_r_asc_c_asc = nn(ord(td, FALSE, FALSE)), t_r_asc_c_desc = nn(ord(td, FALSE, TRUE)),
    t_r_desc_c_asc = nn(ord(td, TRUE, FALSE)), t_r_desc_c_desc = nn(ord(td, TRUE, TRUE)))
  data.frame(tab = nm, t(round(v / v[['asis']], 3)), best = names(which.min(v)))
})
res <- do.call(rbind, res)
print(res, row.names = FALSE)
write.csv(res, file.path(here, 'ordering.csv'), row.names = FALSE)

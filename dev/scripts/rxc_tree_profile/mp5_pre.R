here <- 'analysis/scripts/rxc_tree_profile'
source(file.path(here, 'tables.R'))
for (f in c('rxc_plain', 'rxc_v1', 'rxc_v2')) Rcpp::sourceCpp(file.path(here, paste0(f, '.cpp')))
d <- mp$mp5
t2 <- system.time(p2 <- rxc_v2(d))[['elapsed']]
t1 <- system.time(p1 <- rxc_v1(d))[['elapsed']]
cat('mp5 v2', t2, p2, ' v1', t1, p1, '\n')
t0 <- system.time(p0 <- rxc_plain(d))[['elapsed']]
cat('mp5 pre', t0, p0, '\n')

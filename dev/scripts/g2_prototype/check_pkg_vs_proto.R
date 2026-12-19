# Checks that the package routine (src/rxc_net_g2.cpp, through
# net_g2_cpp) reproduces the prototype's p-values, recorded in
# time_g2.csv, on the 251 screening tables, in every switch setting
# for the version 5 settings and the bounds-only settings.
#
# usage (from the repository root):
#   Rscript analysis/scripts/g2_prototype/check_pkg_vs_proto.R

pkgload::load_all('.', quiet = TRUE)
here <- 'analysis/scripts/rxc_net_bound_profile'
source(file.path(here, 'v5x_tables.R'))
tabs <- c(prof, grid)
pro <- read.csv('analysis/data/derived_data/g2_prototype/time_g2.csv')
stopifnot(nrow(pro) == length(tabs),
  all(vapply(seq_along(tabs), function(i)
    nrow(tabs[[i]]) * ncol(tabs[[i]]) == pro$m[i] * pro$k[i] &&
      sum(tabs[[i]]) == pro$n[i], logical(1))))

kern <- .rxc_net_g2_cpp
p_v5 <- vapply(tabs, function(x) net_g2_cpp(x)$p.value, numeric(1))
p_vt <- vapply(tabs, function(x) {
  storage.mode(x) <- 'integer'
  kern(x, 'g2', FALSE, FALSE, FALSE)
}, numeric(1))
rel <- abs(p_v5 - pro$p_g2) / pro$p_g2
rel_vt <- abs(p_vt - p_v5) / p_v5
cat('tables:', length(tabs), '\n')
cat('package vs prototype, max relative difference:', signif(max(rel), 3),
  '; identical bits on', sum(p_v5 == pro$p_g2), 'tables\n')
cat('package bounds-only vs package version 5, max relative difference:',
  signif(max(rel_vt), 3), '\n')
cat('SAS problems: ', paste(sprintf('%s %.14g', pro$table[1:6],
  p_v5[1:6]), collapse = '; '), '\n')

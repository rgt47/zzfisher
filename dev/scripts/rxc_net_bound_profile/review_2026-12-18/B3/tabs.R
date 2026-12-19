here <- '<workspace>/analysis/scripts/rxc_net_bound_profile'
Sys.setenv(PKG_CXXFLAGS = '-O2')
Rcpp::sourceCpp('<scratch>/review_B3/b3_probe.cpp',
  cacheDir = '<scratch>/review_B3/build')
source(file.path(here, 'v5x_tables.R'))
real <- list(
  real_pathologist = matrix(c(22, 2, 2, 0, 0, 5, 7, 14, 0, 0,
    0, 2, 36, 0, 0, 0, 1, 14, 7, 0, 0, 0, 3, 0, 3), 5, byrow = TRUE),
  real_cars93 = unclass(table(MASS::Cars93$Type, MASS::Cars93$Cylinders)),
  real_mammograms = matrix(c(34, 10, 2, 0, 6, 8, 8, 2, 2, 5, 4, 12,
    0, 1, 2, 14), 4, byrow = TRUE),
  real_sexfun = matrix(c(7, 7, 2, 3, 2, 8, 3, 7, 1, 5, 4, 9,
    2, 8, 9, 14), 4, byrow = TRUE))
real$real_cars93 <- real$real_cars93[, colSums(real$real_cars93) > 0]
cls <- prof[grepl('^mp_', names(prof))]

args <- commandArgs(TRUE)
here <- 'analysis/scripts/rxc_tree_profile'
source(file.path(here, 'tables.R'))
Sys.setenv(PKG_CXXFLAGS = '-O2 -g -fno-omit-frame-pointer -fno-inline')
d0 <- file.path(here, 'noinline'); dir.create(d0, showWarnings = FALSE)
f <- file.path(d0, paste0(args[1], '.cpp'))
file.copy(file.path(here, paste0(args[1], '.cpp')), f, overwrite = TRUE)
Rcpp::sourceCpp(f, cacheDir = d0)
fn <- get(args[1]); d <- mp[[args[2]]]
cat('ready\n'); t0 <- Sys.time()
while (as.numeric(Sys.time() - t0, units = 'secs') < as.numeric(args[3])) fn(d)

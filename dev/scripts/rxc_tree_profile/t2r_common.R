## Shared set-up of the t2r_* scripts (C++ review; baseline t2r_base.cpp): builds the kernels at -O2 with
## Rcpp::sourceCpp and defines raw FEXACT. Variants are given on the
## command line as name=file.cpp:export.
here <- dirname(normalizePath(sub('--file=', '',
  grep('--file=', commandArgs(FALSE), value = TRUE))))
out <- file.path(here, '..', '..', 'data', 'derived_data',
  'rxc_tree_profile')
Sys.setenv(PKG_CXXFLAGS = '-O2')
cache <- file.path(tempdir(), 'build')
build <- function(file) Rcpp::sourceCpp(file, cacheDir = cache)
build(file.path(here, 't2r_base.cpp'))
build(file.path(here, '..', 'rxc_net_bound_profile', 'v5r_all3.cpp'))
k_base <- t2r_base
## current version 5 (body of src/), bound directly: an R closure
## around it would add a call to every timing of version 5
k_v5 <- v5r_all3
parse_vars <- function(a) {
  kern <- list()
  for (v in strsplit(a, '[=:]')) {
    build(file.path(here, v[2]))
    kern[[v[1]]] <- get(v[3])
  }
  kern
}
C_Fexact <- stats:::C_Fexact
fx <- function(x, ws) .Call(C_Fexact, x, c(-1, 100, 0), ws, 30L)
ws_of <- function(x) {
  for (ws in c(2e5, 2e6, 2e7, 2e8)) if (!is.na(tryCatch(fx(x, ws),
    error = function(e) NA))) return(ws)
  NA
}
source(file.path(here, 't2x_tables.R'))
gm <- function(v) exp(mean(log(v)))

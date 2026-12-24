# check_build_flags.R
#
# What an unoptimized build costs. The package is installed twice from
# a copy of the source, once with every C and C++ file compiled at -O0
# and once at -O2 (via R_MAKEVARS_USER; devtools::load_all() compiles
# with -g -O2 ... -g -O0, which is -O0 with assertions on). Each
# install is loaded in its own PSOCK worker, and four kernels and raw
# FEXACT are timed on the same tables in both, interleaved in one
# microbenchmark call per table (15 calls, median). FEXACT comes from
# R itself, so it is the same code in both workers and serves as the
# fixed reference.
#
# usage (from the package root):
#   LIB_O0=<lib> LIB_O2=<lib> Rscript \
#     dev/scripts/timing/check_build_flags.R <tag>
# Output (in ZZFISHER_BENCH_OUT): build_flags_<tag>.csv

tag <- commandArgs(TRUE)[1]
stopifnot(!is.na(tag), nzchar(Sys.getenv('LIB_O0')), nzchar(Sys.getenv('LIB_O2')))
suppressMessages(library(parallel))
here <- dirname(dirname(normalizePath(sub('--file=', '',
  grep('--file=', commandArgs(FALSE), value = TRUE)))))
source(file.path(here, 'rx2_setup.R'))
check_timing_env()
set.seed(20261125)
rand_m2 <- function(m, rho) {
  y <- vapply(rep(rho, m), function(r) sample.int(r + 1L, 1L) - 1L, 1L)
  cbind(y, rho - y)
}
rand_rc <- function(m, c, rho) {
  t(sapply(1:m, function(i) tabulate(sample.int(c, rho, TRUE), c)))
}
tabs <- list()
for (m in c(4, 6, 8)) for (rho in c(4, 10)) for (k in 1:3)
  tabs[[sprintf('m2_%d_%d_%d', m, rho, k)]] <- rand_m2(m, rho)
for (d in list(c(3, 3), c(3, 4), c(4, 4))) for (rho in c(6, 10)) for (k in 1:3)
  tabs[[sprintf('rc_%dx%d_%d_%d', d[1], d[2], rho, k)]] <- rand_rc(d[1], d[2], rho)
tabs <- lapply(tabs, function(x) { storage.mode(x) <- 'integer'; x })
tabs <- tabs[sapply(tabs, function(x) all(colSums(x) > 0) && all(rowSums(x) > 0))]
time_all <- function(cl, lib) {
  clusterCall(cl, function(lib, tabs) {
    suppressMessages(library(zzfisher, lib.loc = lib))
    ns <- asNamespace('zzfisher')
    cf <- stats:::C_Fexact
    k_fx <- function(x) .Call(cf, x, c(-1, 100, 0), 2e5, 30L)
    k_sweep <- get('.rx2_net_sweep_cpp', ns)
    k_treec <- get('.rx2_tree_peak_c', ns)
    k_v5 <- get('.rxc_net_tree_cpp', ns)
    k_dp <- get('.rxc_tree_twocol_cpp', ns)
    out <- list()
    for (nm in names(tabs)) {
      x <- tabs[[nm]]
      ks <- if (ncol(x) == 2) c('k_fx', 'k_sweep', 'k_treec') else
        c('k_fx', 'k_v5', 'k_dp')
      ex <- lapply(ks, function(k) call(k, quote(x)))
      names(ex) <- ks
      for (e in ex) eval(e)
      mb <- microbenchmark::microbenchmark(list = ex, times = 15L,
        control = list(order = 'random'))
      med <- tapply(mb$time, mb$expr, stats::median) / 1e3
      out[[nm]] <- data.frame(table = nm, routine = sub('^k_', '', ks),
        us = as.numeric(med[ks]))
    }
    do.call(rbind, out)
  }, lib, tabs)[[1]]
}
res <- list()
for (opt in c('O0', 'O2')) {
  cl <- makePSOCKcluster(1)
  r <- time_all(cl, Sys.getenv(paste0('LIB_', opt)))
  stopCluster(cl)
  r$build <- opt
  res[[opt]] <- r
}
res <- do.call(rbind, res)
res$tag <- tag
write.csv(res, file.path(out_dir, sprintf('build_flags_%s.csv', tag)),
  row.names = FALSE)
w <- reshape(res[, c('table', 'routine', 'build', 'us')],
  idvar = c('table', 'routine'), timevar = 'build', direction = 'wide')
w$ratio <- w$us.O0 / w$us.O2
print(round(do.call(rbind, tapply(w$ratio, w$routine, function(r)
  c(median = median(r), min = min(r), max = max(r)))), 2))

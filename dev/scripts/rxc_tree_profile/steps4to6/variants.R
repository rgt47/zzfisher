## Build variant kernels with sourceCpp (-O2) and A/B them.
## Usage: Rscript variants.R <check|time> name=file.cpp ...
S <- '<scratch>'
library(fisherexacttestrx2, lib.loc = file.path(S, 'o2lib'))
memo <- get('.rxc_tree_dp_cpp', asNamespace('fisherexacttestrx2'))  # step-1 reference
source('<workspace>/analysis/scripts/rxc_tree_profile/tables.R')
args <- commandArgs(TRUE)
mode <- args[1]
specs <- strsplit(args[-1], '=')
ks <- list()
for (sp in specs) {
  src <- readLines(file.path(S, 'step4', sp[2]))
  src <- sub('Rcpp::export\\(name = "\\.rxc_tree_dp_cpp"\\)', 'Rcpp::export',
             src)
  src <- sub('double rxc_tree_dp_cpp\\(', paste0('double k_', sp[1], '('), src)
  f <- file.path(S, 'step4', 'build', paste0('k_', sp[1], '.cpp'))
  dir.create(dirname(f), showWarnings = FALSE)
  writeLines(src, f)
  Rcpp::sourceCpp(f, env = environment())
  ks[[sp[1]]] <- get(paste0('k_', sp[1]))
}
if (mode == 'check') {
  set.seed(7)
  worst <- 0
  for (it in 1:800) {
    m <- sample(2:6, 1); cc <- sample(2:6, 1); n <- sample(4:30, 1)
    r <- as.integer(rmultinom(1, n, rep(1, m)))
    cm <- as.integer(rmultinom(1, n, rep(1, cc)))
    d <- r2dtable(1, r, cm)[[1]]
    ref <- memo(d)
    for (nm in names(ks)) {
      e <- abs(ks[[nm]](d) - ref) / ref
      if (e > 1e-9) stop(sprintf('%s wrong on case %d: %g', nm, it, e))
      worst <- max(worst, e)
    }
  }
  for (nm in names(mp)[1:3]) for (k in names(ks)) {
    stopifnot(abs(ks[[k]](mp[[nm]]) - memo(mp[[nm]])) < 1e-9 * memo(mp[[nm]]))
  }
  cat('check ok, 800 random + mp1-3, worst rel', worst, '\n')
} else {
  tm <- function(f, d) {
    t1 <- system.time(p <- f(d))[['elapsed']]
    if (t1 > 3) return(c(t1, p))
    if (t1 > 0.2) return(c(min(t1, replicate(2, system.time(f(d))[['elapsed']])), p))
    kk <- 1L
    repeat { t <- system.time(for (i in seq_len(kk)) f(d))[['elapsed']]; if (t > 0.2) break; kk <- kk * 4L }
    c(min(t, replicate(2, system.time(for (i in seq_len(kk)) f(d))[['elapsed']])) / kk, p)
  }
  tabs <- c(mp[c('mp1', 'mp2', 'mp3', 'mp4')], rnd)
  if (Sys.getenv('WITH_MP5') == '1') tabs$mp5 <- mp$mp5
  res <- lapply(names(tabs), function(nm) {
    d <- tabs[[nm]]
    v <- sapply(ks, function(f) tm(f, d))
    stopifnot(max(abs(v[2, ] - v[2, 1])) <= 1e-9 * v[2, 1])
    out <- data.frame(tab = nm, base_ms = 1e3 * v[1, 1])
    for (k in names(ks)[-1]) out[[paste0(k, '_x')]] <- round(v[1, 1] / v[1, k], 3)
    out
  })
  res <- do.call(rbind, res)
  print(format(res, digits = 3), row.names = FALSE)
  out <- Sys.getenv('OUT')
  if (nzchar(out)) write.csv(res, file.path(S, 'step4', out), row.names = FALSE)
}

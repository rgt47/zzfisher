## Edge inputs for the C++ review: non-integer input, empty tables,
## observed probabilities below the smallest normal double, a time
## limit as a stand-in for a user interrupt, and the size of the pool
## of last-column tables.
## usage: Rscript t2r_edge.R
## Output: derived_data/rxc_tree_profile/t2r_edge.txt
here <- dirname(normalizePath(sub('--file=', '', grep('--file=',
  commandArgs(FALSE), value = TRUE))))
out <- file.path(here, '..', '..', 'data', 'derived_data', 'rxc_tree_profile')
Sys.setenv(PKG_CXXFLAGS = '-O2')
cache <- file.path(tempdir(), 'build')
for (f in c('t2r_base.cpp', 't2r_all.cpp', 't2x_count.cpp'))
  Rcpp::sourceCpp(file.path(here, f), cacheDir = cache)
Rcpp::sourceCpp(file.path(here, '..', 'rxc_net_bound_profile',
  'v5r_all3.cpp'), cacheDir = cache)
sink(file.path(out, 't2r_edge.txt'), split = TRUE)
x <- matrix(c(3L, 1L, 0L, 1L, 2L, 2L, 0L, 2L, 4L), 3)
cat('double input x + 0.7: kernel', t2r_base(x + 0.7), ' kernel on x',
  t2r_base(x), ' fisher.test(x + 0.7)',
  tryCatch(fisher.test(x + 0.7)$p.value, error = function(e) NA), '\n')
try_k <- function(z) tryCatch(format(t2r_base(z)), error = function(e)
  paste('error:', conditionMessage(e)))
cat('all-zero 3 x 3:', try_k(matrix(0L, 3, 3)), '\n')
cat('one nonzero cell:', try_k(matrix(c(5L, 0L, 0L, 0L, 0L, 0L, 0L, 0L, 0L), 3)), '\n')
cat('zero row and column:', try_k(rbind(c(1L, 0L, 2L), 0L, c(2L, 0L, 1L))),
  ' fisher', fisher.test(rbind(c(1L, 2L), c(2L, 1L)))$p.value, '\n')
cat('\nobserved probability near and below the smallest normal double\n')
for (k in c(200L, 215L, 220L, 240L)) {
  y <- diag(k, 3)
  lp <- 3 * lfactorial(k) - lfactorial(3 * k)
  cat(sprintf('diag(%d, 3): log10 P_obs %.1f  base %.6e  all %.6e  v5 %.6e\n',
    k, lp / log(10), t2r_base(y), t2r_all(y), v5r_all3(y)))
}
cat('\ntime limit of 0.3 s on a table that takes about 1 s (mp4)\n')
mp4 <- matrix(c(1,1,1,0,0,0,1,2,4, 4,4,4,5,5,5,6,5,0, 1,1,1,0,0,0,1,2,4),
  nrow = 3, byrow = TRUE); storage.mode(mp4) <- 'integer'
for (nm in c('t2r_base', 't2r_all')) {
  f <- get(nm)
  t0 <- proc.time()[['elapsed']]
  ## the limit stays armed until it is reset, so the reset sits inside
  ## the handlers
  r <- tryCatch(tryCatch({ setTimeLimit(elapsed = 0.3); f(mp4) },
    finally = setTimeLimit(elapsed = Inf)),
    error = function(e) { setTimeLimit(elapsed = Inf)
      paste('stopped:', conditionMessage(e)) },
    ## Rcpp::checkUserInterrupt reports the limit as an interrupt
    interrupt = function(e) { setTimeLimit(elapsed = Inf)
      'stopped by an interrupt condition' })
  cat(sprintf('%s: %s after %.2f s\n', nm, format(r),
    proc.time()[['elapsed']] - t0))
}
cat('\npool of last-column tables (unchanged pre-study kernel counters;\n',
  'the memo is the same): builds x doubles per build\n')
mp <- list(mp3 = matrix(c(2,0,1,2,6,5, 1,3,1,1,1,2, 1,0,3,1,0,0, 1,2,1,2,0,0),
  nrow = 4, byrow = TRUE), mp4 = mp4,
  mp5 = matrix(c(1,2,2,1,1,0, 2,0,0,2,3,0, 0,1,1,1,2,7, 1,1,2,0,0,0,
    0,1,1,1,1,0), nrow = 5, byrow = TRUE))
for (nm in names(mp)) {
  z <- mp[[nm]]; storage.mode(z) <- 'integer'
  cc <- t2x_count(z)$counts
  cat(sprintf('%s: %0.f builds, %.0f doubles each, %.1f MB; %.0f visits\n', nm,
    cc[['builds']], 2 * cc[['tabsize']],
    cc[['builds']] * 2 * cc[['tabsize']] * 8 / 1e6, cc[['lastcol']]))
}
sink()

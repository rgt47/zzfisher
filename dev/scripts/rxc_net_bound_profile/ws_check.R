here <- dirname(normalizePath(sub('--file=', '',
  grep('--file=', commandArgs(FALSE), value = TRUE))))
out <- file.path(here, '..', '..', 'data', 'derived_data',
  'rxc_net_bound_profile')
dir.create(out, showWarnings = FALSE)
suppressMessages(library(microbenchmark))
source(file.path(here, 'tables.R'))
C_Fexact <- stats:::C_Fexact
fx <- function(x, ws) .Call(C_Fexact, x, c(-1, 100, 0), ws, 30L)
cat('fisher.test default workspace:', formals(stats::fisher.test)$workspace,
  '\n')
for (nm in names(tabs)[1:6]) {
  x <- tabs[[nm]]
  t <- sapply(c(2e5, 2e6), function(ws) {
    ok <- tryCatch({ fx(x, ws); TRUE }, error = function(e) FALSE)
    if (!ok) return(NA)
    median(microbenchmark(fx(x, ws), times = 31L)$time) / 1e3
  })
  cat(sprintf('%s  ws=2e5 %9.1f us   ws=2e6 %9.1f us\n', nm, t[1], t[2]))
}

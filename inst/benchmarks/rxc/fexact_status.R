## FEXACT's outcome on one table, found in a separate R process: the
## smallest workspace that succeeds, its p-value, and whether that value
## is wrong. Before R 4.4.3, FEXACT's 32-bit path counts could overflow
## without an error (R NEWS 4.4.3), and the p-value could be too small. The separate process
## also protects the timing run from a crash inside FEXACT.
##
## ref is the p-value of an exact routine that does not use FEXACT.
## Returns a list: ws (NA if no workspace gives the right p-value), p,
## and wrong (TRUE if FEXACT returned a value that differs from ref).
fexact_status <- function(x, ref, tol = 1e-8) {
  fi <- tempfile(fileext = '.rds')
  fo <- tempfile(fileext = '.rds')
  on.exit(unlink(c(fi, fo)))
  saveRDS(x, fi)
  code <- paste0(
    "x <- readRDS('", fi, "'); r <- c(NA, NA); ",
    'for (ws in c(2e5, 2e6, 2e7, 2e8)) { ',
    'p <- tryCatch(.Call(stats:::C_Fexact, x, c(-1, 100, 0), ws, 30L), ',
    'error = function(e) NA); ',
    'if (!is.na(p)) { r <- c(ws, p); break } }; ',
    "saveRDS(r, '", fo, "')")
  system2(file.path(R.home('bin'), 'Rscript'), c('-e', shQuote(code)),
    stdout = FALSE, stderr = FALSE)
  r <- if (file.exists(fo)) readRDS(fo) else c(NA, NA)
  wrong <- !is.na(r[2]) && abs(r[2] - ref) / ref > tol
  list(ws = if (wrong) NA else r[1], p = r[2], wrong = wrong)
}

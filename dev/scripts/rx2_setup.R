# rx2_setup.R
#
# Paths shared by the maintained r x 2 scripts. Sourced, not run. The
# calling script sets here, the folder of rx2_setup.R.
#
# Environment variables:
#   ZZFISHER_LIB        library holding an R CMD INSTALL build of
#                       zzfisher (default: the first library). Do not
#                       time pkgload::load_all() builds; they are not
#                       optimized.
#   ZZFISHER_BENCH_OUT  output folder (default: results/ next to the
#                       scripts)

pkg_lib <- Sys.getenv('ZZFISHER_LIB', .libPaths()[1])
out_dir <- Sys.getenv('ZZFISHER_BENCH_OUT', file.path(here, 'results'))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# With MallocSpaceEfficient set, macOS hands out FEXACT's workspace
# much more slowly, which inflates its times. The variable is read when
# a process starts, so it cannot be unset from here.
check_timing_env <- function() {
  if (nzchar(Sys.getenv('MallocSpaceEfficient'))) {
    stop('MallocSpaceEfficient is set. Run the script with ',
         'env -u MallocSpaceEfficient Rscript <script>', call. = FALSE)
  }
}

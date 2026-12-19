// fork_touch.cpp
// Test routines for check_fork_cause.R: each allocates a buffer the
// way FEXACT allocates its workspace (R_alloc, released when the .Call
// returns) and writes one byte per 4 KB, so every page of the buffer is
// touched. touch_small does the same arithmetic without allocating.
#include <Rcpp.h>
using namespace Rcpp;

// [[Rcpp::export]]
int touch_alloc(double bytes) {
  const size_t n = (size_t)bytes;
  char* p = R_alloc(n, 1);
  int s = 0;
  for (size_t i = 0; i < n; i += 4096) {
    p[i] = (char)i;
    s += p[i];
  }
  return s;
}

// [[Rcpp::export]]
int touch_small(double bytes) {
  const size_t n = (size_t)bytes;
  int s = 0;
  for (size_t i = 0; i < n; i += 4096) s += (char)i;
  return s;
}

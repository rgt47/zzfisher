// t2x_noop.cpp
// Call-overhead probes for the tree speedup study: an exported
// function that reads one cell and returns, with and without the
// RNG scope that Rcpp adds by default.
#include <Rcpp.h>
using namespace Rcpp;
// [[Rcpp::export(name = "t2x_noop_rng")]]
double t2x_noop_rng_cpp(IntegerMatrix dat) { return dat[0]; }
// [[Rcpp::export(name = "t2x_noop", rng = false)]]
double t2x_noop_cpp(IntegerMatrix dat) { return dat[0]; }

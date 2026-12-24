// rx2_checks.h
// Checks shared by the r x 2 kernels that work with products
// (rx2_net_sweep.cpp, rx2_tree_scan.cpp).
#ifndef ZZFISHER_RX2_CHECKS_H
#define ZZFISHER_RX2_CHECKS_H

#include <Rcpp.h>
#include <cfloat>
#include <climits>
#include <cmath>
#include <cstdint>

// Two columns, no NA, no negative entry, and a total that fits an int.
inline void check_rx2_counts(const Rcpp::IntegerMatrix& dat) {
  if (dat.ncol() != 2) Rcpp::stop("dat must have exactly 2 columns");
  int64_t total = 0;
  for (int v : dat) {
    if (v == NA_INTEGER) Rcpp::stop("dat must not contain NA");
    if (v < 0) Rcpp::stop("dat entries must be non-negative");
    total += v;
  }
  if (total > INT_MAX - 2) Rcpp::stop("table total too large");
}

// Collects the product of the observed table's row factors.
struct Threshold {
  double t = 1.0 + 3.45254e-7;   // the product, with the tie tolerance
  double log_bound = 0.0;        // log of t * prod(row total + 1)

  void add_row(int row_total, double factor) {
    t *= factor;
    // -745 is below the log of the smallest positive double
    log_bound += (factor > 0.0 ? std::log(factor) : -745.0) +
                 std::log(row_total + 1.0);
  }
  // A product below DBL_MIN has lost its precision, and so has every
  // comparison with it. The p-value is at most exp(log_bound) / all,
  // where all is the sum of the products over all tables: return TRUE
  // if that is below DBL_MIN, so that 0 is the answer in double
  // precision. Otherwise the table has too many rows for products.
  bool p_is_zero(double log_all) const {
    if (t >= DBL_MIN) return false;
    if (log_bound - log_all < std::log(DBL_MIN)) return true;
    Rcpp::stop("table out of range for products of probabilities");
  }
};

#endif

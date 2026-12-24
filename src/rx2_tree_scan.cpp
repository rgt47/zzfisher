// rx2_tree_scan.cpp
// Fisher's exact test for m x 2 tables: a depth-first search over the
// rows with exact bounds, written to be short.
//
// With both margins fixed, P(y) is proportional to the product over
// rows of choose(r_k, y_k). Backward passes tabulate, for every row k
// and every number a of outcomes still to be placed, the largest
// (hi), the smallest (lo) and the sum (all) of the products over the
// ways to complete the table. The search places one row at a time.
// If even the largest completion is no more probable than the
// observed table, the whole family counts and its sum is added. If
// the smallest completion is more probable, the family is skipped.
// Otherwise the search goes one row deeper. Partial tables are never
// merged, so the work grows with the number of partial tables.
//
// No logarithms are used. Each row's factors are choose(r, y) odds^y,
// divided by the largest in the row. Since the y_k sum to a fixed
// total, the power of odds is the same for every table and changes no
// comparison. With odds = c / (n - c) the factors near the expected
// counts are close to 1, so the products of probable tables neither
// overflow nor underflow, however large the rows are.
#include <Rcpp.h>
#include "rx2_checks.h"
#include <algorithm>
#include <vector>

namespace {
struct Tree {
  int m, w;                       // rows; width of the bound tables
  std::vector<int> r, R;          // row totals; totals of rows k..m-1
  std::vector<std::vector<double>> g;   // row factors, largest = 1
  std::vector<double> hi, lo, all;  // max, min, sum over completions
  double t;

  void bounds(int c1) {
    hi.assign((m + 1) * w, 0.0);
    lo = all = hi;
    hi[m * w] = lo[m * w] = all[m * w] = 1.0;
    for (int k = m - 1; k >= 0; --k)
      for (int a = 0; a <= std::min(c1, R[k]); ++a) {
        double h = 0.0, l = R_PosInf, s = 0.0;
        for (int y = std::max(0, a - R[k + 1]); y <= std::min(r[k], a); ++y) {
          const int i = (k + 1) * w + a - y;
          h = std::max(h, g[k][y] * hi[i]);
          l = std::min(l, g[k][y] * lo[i]);
          s += g[k][y] * all[i];
        }
        hi[k * w + a] = h;
        lo[k * w + a] = l;
        all[k * w + a] = s;
      }
  }
  // Each call returns its own subtotal. One running total over all
  // branches lost seven digits on a table with 24 rows.
  double walk(int k, int a, double q) {
    double p = 0.0;
    for (int y = std::max(0, a - R[k + 1]); y <= std::min(r[k], a); ++y) {
      const double v = q * g[k][y];
      const int i = (k + 1) * w + a - y;
      if (v * hi[i] <= t) p += v * all[i];           // all count
      else if (v * lo[i] <= t) p += walk(k + 1, a - y, v);  // some do
    }
    return p;
  }
};
}  // namespace

// [[Rcpp::export(name = ".rx2_tree_scan_cpp", rng = false)]]
double rx2_tree_scan_cpp(const Rcpp::IntegerMatrix &dat) {
  check_rx2_counts(dat);
  Tree s;
  s.m = dat.nrow();
  const int c0 = Rcpp::sum(dat(Rcpp::_, 0)), c1 = Rcpp::sum(dat(Rcpp::_, 1));
  const int col = c0 > c1, c = std::min(c0, c1);
  if (c == 0) return 1.0;
  const double odds = double(c) / std::max(c0, c1);
  std::vector<std::pair<int, int>> rows;   // (row total, count)
  for (int i = 0; i < s.m; ++i)
    rows.push_back({dat(i, 0) + dat(i, 1), dat(i, col)});
  std::sort(rows.begin(), rows.end());
  s.w = c + 1;
  Threshold obs;
  s.R.assign(s.m + 1, 0);
  for (const auto& x : rows) {
    const int r = x.first, mode = (r + 1.0) * c / (c0 + c1);
    std::vector<double> g(r + 1, 1.0);
    for (int y = mode; y < r; ++y) g[y + 1] = g[y] * (r - y) / (y + 1) * odds;
    for (int y = mode; y > 0; --y) g[y - 1] = g[y] * y / (r - y + 1) / odds;
    s.r.push_back(r);
    obs.add_row(r, g[x.second]);
    s.g.push_back(g);
  }
  for (int k = s.m - 1; k >= 0; --k) s.R[k] = s.R[k + 1] + s.r[k];
  s.t = obs.t;
  s.bounds(c);
  if (!std::isfinite(s.all[c])) Rcpp::stop("table has too many rows");
  if (obs.p_is_zero(std::log(s.all[c]))) return 0.0;
  return std::min(1.0, s.walk(0, c, 1.0) / s.all[c]);
}

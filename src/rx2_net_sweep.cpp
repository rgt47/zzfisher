// rx2_net_sweep.cpp
// Fisher's exact test for m x 2 tables by the network algorithm.
//
// The table is filled one row at a time. The state after k rows is the
// number a of outcomes still to be placed. Partial tables that reach
// the same state have the same completions, so they are kept together,
// as a sorted list of records (product so far, probability).
//
// With both margins fixed, P(y) is proportional to the product over
// rows of choose(r_k, y_k). A backward pass tabulates for every state
// the largest (hi) and the smallest (lo) product over its completions,
// and their probability (all). The forward pass moves each record one row on.
// If even its largest completion is no more probable than the observed
// table, the whole family counts and its sum is added. If its smallest
// completion is more probable, the record is dropped. Otherwise it is
// merged into the list of the next state. The last two rows need one
// sum per record.
//
// No logarithms are used. Each row's factors are choose(r, y) odds^y,
// divided by the largest in the row. Since the y_k sum to a fixed
// total, the power of odds is the same for every table and changes no
// comparison. With odds = c / (n - c) the factors near the expected
// counts are close to 1, however large the rows are.
//
// Probabilities use the same factors divided by their row sum. They
// are carried next to the products, instead of counts of tables, which
// overflowed on tables with about 700 rows.
//
// Storage grows with the number of records; there is no workspace.

#include <Rcpp.h>
#include "rx2_checks.h"
#include <algorithm>
#include <numeric>
#include <utility>
#include <vector>

namespace {
struct Record { double q, u; };  // product so far; probability

struct Sweep {
  int m, c, w;                      // rows; outcomes; table width c + 1
  std::vector<int> r, R;            // row totals; totals of rows k..m-1
  std::vector<double> hi, lo, all;  // max, min, probability of completions
  std::vector<std::vector<double>> g;  // row factors, largest = 1
  std::vector<double> s;            // 1 / sum of the factors of a row
  double log_s = 0.0;               // sum of their logs
  Threshold obs;
  double t;                         // threshold on the product
  size_t work = 0;                  // steps since the last interrupt check

  // Let the user stop a long run; rare enough to cost nothing.
  void tick(size_t steps) {
    if ((work += steps) < 5000000) return;
    work = 0;
    Rcpp::checkUserInterrupt();
  }

  explicit Sweep(const Rcpp::IntegerMatrix& dat) : m(dat.nrow()), R(m + 1) {
    const int c0 = Rcpp::sum(dat(Rcpp::_, 0));
    const int c1 = Rcpp::sum(dat(Rcpp::_, 1));
    c = std::min(c0, c1);
    w = c + 1;
    if (c == 0) return;
    const double odds = double(c) / std::max(c0, c1);
    std::vector<std::pair<int, int>> rows;  // (row total, count)
    for (int i = 0; i < m; ++i)
      rows.push_back({dat(i, 0) + dat(i, 1), dat(i, c0 > c1)});
    std::sort(rows.begin(), rows.end());
    for (const auto& x : rows) {
      const int n = x.first, mode = (n + 1.0) * c / (c0 + c1);
      std::vector<double> f(n + 1, 1.0);
      for (int y = mode; y < n; ++y)
        f[y + 1] = f[y] * (n - y) / (y + 1) * odds;
      for (int y = mode; y > 0; --y)
        f[y - 1] = f[y] * y / ((n - y + 1) * odds);
      obs.add_row(n, f[x.second]);
      s.push_back(1.0 / std::accumulate(f.begin(), f.end(), 0.0));
      log_s += std::log(s.back());
      r.push_back(n);
      g.push_back(std::move(f));
    }
    for (int k = m - 1; k >= 0; --k) R[k] = R[k + 1] + r[k];
    t = obs.t;
    bounds();
  }
  // Row k from row k + 1, only for the totals that can occur.
  void bounds() {
    const size_t size = size_t(m + 1) * w;
    hi.assign(size, 0.0);
    lo.assign(size, R_PosInf);
    all = hi;
    hi[size - w] = lo[size - w] = all[size - w] = 1.0;
    for (int k = m - 1; k >= 0; --k) {
      const int a0 = std::max(0, c - (R[0] - R[k])), a1 = std::min(c, R[k]);
      double *H = &hi[k * w], *L = &lo[k * w], *S = &all[k * w];
      for (int y = 0; y <= r[k]; ++y) {
        tick(a1 - a0 + 1);
        for (int a = std::max(a0, y); a <= std::min(a1, y + R[k + 1]); ++a) {
          H[a] = std::max(H[a], g[k][y] * H[w + a - y]);
          L[a] = std::min(L[a], g[k][y] * L[w + a - y]);
          S[a] += g[k][y] * s[k] * S[w + a - y];
        }
      }
    }
  }
  std::vector<Record> tmp;          // working storage, kept for reuse
  std::vector<double> e, sum;

  // Merge the records b..e, scaled by f, into the sorted list d.
  // Records whose products agree to 1e-12 become one. fu scales the
  // probabilities.
  void merge(std::vector<Record>& d, const Record* b, const Record* end,
             double f, double fu) {
    if (d.empty()) {
      d.reserve(end - b);
      for (; b < end; ++b) d.push_back({b->q * f, b->u * fu});
      return;
    }
    tmp.clear();
    auto put = [&](double q, double u) {
      if (!tmp.empty() && q - tmp.back().q <= 1e-12 * tmp.back().q)
        tmp.back().u += u;
      else
        tmp.push_back({q, u});
    };
    for (const Record& x : d) {
      for (; b < end && b->q * f < x.q; ++b) put(b->q * f, b->u * fu);
      put(x.q, x.u);
    }
    for (; b < end; ++b) put(b->q * f, b->u * fu);
    d.assign(tmp.begin(), tmp.end());
  }
  // Two rows left: sort the products of their factors once, then each
  // record needs one sum. The cut only moves down as q grows.
  double last_two(int a, const std::vector<Record>& recs) {
    const int k = m - 2, y0 = std::max(0, a - r[k + 1]);
    e.clear();
    sum.assign(1, 0.0);
    for (int y = y0; y <= std::min(r[k], a); ++y)
      e.push_back(g[k][y] * g[k + 1][a - y]);
    std::sort(e.begin(), e.end());
    for (double x : e) sum.push_back(sum.back() + x);
    const double s2 = s[k] * s[k + 1];
    double p = 0.0;
    size_t j = e.size();
    for (const Record& x : recs) {
      while (j > 0 && x.q * e[j - 1] > t) --j;
      p += x.u * s2 * sum[j];
    }
    return p;
  }
  double sweep() {
    if (hi[c] <= t) return all[c];
    double p = 0.0;
    std::vector<std::vector<Record>> now(w), next(w);
    now[c].push_back({1.0, 1.0});
    for (int k = 0; k < m - 2; ++k, now.swap(next))
      for (int a = 0; a <= c; ++a) {
        if (now[a].empty()) continue;
        const Record *b = now[a].data(), *end = b + now[a].size();
        for (int y = std::max(0, a - R[k + 1]); y <= std::min(r[k], a); ++y) {
          const int i = (k + 1) * w + a - y;
          const double f = g[k][y], fu = f * s[k], h = f * hi[i], l = f * lo[i];
          const Record* x = b;
          double u = 0.0;
          for (; x < end && x->q * h <= t; ++x) u += x->u;
          p += u * fu * all[i];             // every completion counts
          const Record* z = x;
          while (z < end && z->q * l <= t) ++z;
          tick((z - b) + next[a - y].size());
          if (x < z) merge(next[a - y], x, z, f, fu);  // some count
        }
        now[a].clear();
      }
    for (int a = 0; a <= c; ++a)
      if (!now[a].empty()) p += last_two(a, now[a]);
    return p;
  }
};
}  // namespace

// [[Rcpp::export(name = ".rx2_net_sweep_cpp", rng = false)]]
double rx2_net_sweep_cpp(const Rcpp::IntegerMatrix &dat) {
  check_rx2_counts(dat);
  if (dat.nrow() < 2) return 1.0;
  Sweep s(dat);
  if (s.c == 0) return 1.0;
  if (s.obs.p_is_zero(std::log(s.all[s.c]) - s.log_s)) return 0.0;
  return std::min(1.0, s.sweep() / s.all[s.c]);
}

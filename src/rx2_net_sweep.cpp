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
// merged into the list of the next state. With two rows left, the
// completions that count are the two ends of the range, so their sum
// only grows from one record to the next.
//
// No logarithms are used. Each row's factors are choose(r, y) odds^y,
// divided by the largest in the row, and only for the counts that can
// occur. Since the y_k sum to a fixed total, the power of odds is the
// same for every table and changes no comparison. With odds =
// c / (n - c) the factors near the expected counts are close to 1,
// however large the rows are.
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

  // choose(n, y) odds^y for y = y0..y1, divided by the largest.
  static std::vector<double> factors(int n, double odds, int y0, int y1) {
    const int mode = (n + 1.0) * odds / (1.0 + odds);
    const int top = std::min(std::max(mode, y0), y1);
    std::vector<double> f(y1 + 1, 0.0);
    // Ratios of neighbors first: these divisions do not wait for each
    // other, as they would in the products.
    for (int y = top; y < y1; ++y) f[y + 1] = (n - y) * odds / (y + 1);
    for (int y = top; y > y0; --y) f[y - 1] = y / ((n - y + 1) * odds);
    f[top] = 1.0;
    for (int y = top; y < y1; ++y) f[y + 1] *= f[y];
    for (int y = top; y > y0; --y) f[y - 1] *= f[y];
    return f;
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
      const int n = x.first;
      // only the counts that can occur, given the other rows
      std::vector<double> f =
        factors(n, odds, std::max(0, n - std::max(c0, c1)), std::min(n, c));
      obs.add_row(n, f[x.second]);
      s.push_back(1.0 / std::accumulate(f.begin(), f.end(), 0.0));
      log_s += std::log(s.back());
      r.push_back(n);
      g.push_back(std::move(f));
    }
    for (int k = m - 1; k >= 0; --k) R[k] = R[k + 1] + r[k];
    t = obs.t;
    bounds(odds);
  }
  // Row k from row k + 1, only for the totals that can occur. For small
  // rows every y is tried. For large rows three facts save most of the
  // work. The factors rise and then fall, with falling ratios.
  // - The best y is near the proportional share of a: start there, climb.
  // - A smallest product leaves at most one row strictly between 0 and
  //   its total, so y is 0, r[k], or a minus a sum of later row totals.
  // - The probabilities are binomial, up to a constant.
  void bounds(double odds) {
    const size_t size = size_t(m + 1) * w;
    hi.assign(size, 0.0);
    lo.assign(size, R_PosInf);
    all = hi;
    // One row left: its factors are the only completions.
    for (int a = std::max(0, c - R[0] + r[m - 1]); a <= std::min(c, r[m - 1]);
         ++a) {
      const size_t i = size_t(m - 1) * w + a;
      hi[i] = lo[i] = g[m - 1][a];
      all[i] = hi[i] * s[m - 1];
    }
    std::vector<int> sums(1, 0);        // sums of the later row totals
    if (r[m - 1] <= c) sums.push_back(r[m - 1]);
    for (int k = m - 2; k >= 0; --k) {
      const int a0 = std::max(0, c - (R[0] - R[k])), a1 = std::min(c, R[k]);
      const double *G = g[k].data(), *H = &hi[(k + 1) * w],
                   *L = &lo[(k + 1) * w], *S = &all[(k + 1) * w];
      const bool few = a1 - a0 > 1 && 2 * sums.size() < size_t(r[k]);
      tick((a1 - a0 + 1) * (few ? sums.size() : size_t(r[k])));
      if (!few) {                       // the sums only become more
        for (int a = a0; a <= a1; ++a) try_all(k, a, G, H, L, S);
        continue;
      }
      const std::vector<double> f = factors(R[k], odds, a0, a1);
      const int top = std::max_element(f.begin(), f.end()) - f.begin();
      try_all(k, top, G, H, L, S);
      const double scale = all[k * w + top];
      const double share = double(r[k]) / R[k];
      for (int a = a0; a <= a1; ++a) {
        const int y0 = std::max(0, a - R[k + 1]), y1 = std::min(r[k], a);
        int y = std::min(std::max(int(a * share + 0.5), y0), y1);
        while (y < y1 && G[y + 1] * H[a - y - 1] > G[y] * H[a - y]) ++y;
        while (y > y0 && G[y - 1] * H[a - y + 1] > G[y] * H[a - y]) --y;
        double low = std::min(G[y0] * L[a - y0], G[y1] * L[a - y1]);
        for (int x : sums)
          if (a - x >= y0 && a - x <= y1) low = std::min(low, G[a - x] * L[x]);
        hi[k * w + a] = G[y] * H[a - y];
        lo[k * w + a] = low;
        all[k * w + a] = f[a] * scale;
      }
      const size_t old = sums.size();
      for (size_t i = 0; i < old; ++i)
        if (sums[i] + r[k] <= c) sums.push_back(sums[i] + r[k]);
      std::inplace_merge(sums.begin(), sums.begin() + old, sums.end());
      sums.erase(std::unique(sums.begin(), sums.end()), sums.end());
    }
  }
  void try_all(int k, int a, const double* G, const double* H,
               const double* L, const double* S) {
    double h = 0.0, l = R_PosInf, u = 0.0;
    const int y1 = std::min(r[k], a);
    for (int y = std::max(0, a - R[k + 1]); y <= y1; ++y) {
      h = std::max(h, G[y] * H[a - y]);
      l = std::min(l, G[y] * L[a - y]);
      u += G[y] * S[a - y];
    }
    hi[k * w + a] = h;
    lo[k * w + a] = l;
    all[k * w + a] = u * s[k];
  }
  std::vector<Record> tmp;          // working storage, kept for reuse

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
  // Two rows left: the products of their factors rise and then fall, so
  // those that count for a record are the two ends of the range. From
  // the largest q to the smallest the ends only grow.
  double last_two(int a, const std::vector<Record>& recs) {
    const int k = m - 2;
    const double *G = g[k].data(), *F = g[k + 1].data();
    int y0 = std::max(0, a - r[k + 1]), y1 = std::min(r[k], a);
    double p = 0.0, sum = 0.0;
    tick(y1 - y0 + recs.size());
    for (auto x = recs.rbegin(); x != recs.rend(); ++x) {
      for (double e; y0 <= y1 && x->q * (e = G[y0] * F[a - y0]) <= t; ++y0)
        sum += e;
      for (double e; y0 <= y1 && x->q * (e = G[y1] * F[a - y1]) <= t; --y1)
        sum += e;
      p += x->u * sum;
    }
    return p * s[k] * s[k + 1];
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

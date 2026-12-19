// rxc_net_simple.cpp
//
// Fisher's exact test for an m x c table: a short, readable network
// algorithm. It is meant as a reference implementation, written to
// be checked by reading, not as the fastest routine in the package.
//
// The p-value is the total null probability of the tables whose
// probability is at most that of the observed table (the
// significance region S). The algorithm fills the table one column
// at a time and uses five facts.
//
// 1. Shared futures. After some columns are filled, the ways to
//    finish the table depend only on the row totals still to be
//    placed (the residual rows), not on how they arose. Partial
//    tables with the same residual rows are a single "state".
//    Rows are interchangeable for this purpose, so the residual
//    rows are stored sorted.
//
// 2. Exact extremes of the future. For every state, the largest
//    and smallest log-probability that any completion can add are
//    computed exactly, by backward induction over the remaining
//    columns, and stored. This is the m x 2 dynamic program of the
//    companion papers, with a vector state.
//
// 3. Closed-form future mass. Summed over all completions of a
//    state, prod 1/y_ij! equals N'! / (prod r'_i! prod c'_k!), where
//    r' are the residual rows, c' the remaining column totals and
//    N' their sum. So the total probability below a state is known
//    without visiting it.
//
// 4. Three-way classification. The tables more probable than the
//    observed one form a convex region. For a partial table with
//    accumulated log-weight q at a state:
//      - if even its most probable completion is in S, every
//        completion is: add the closed-form mass and stop;
//      - if even its least probable completion is outside S, none
//        is: drop it;
//      - otherwise it straddles the boundary and is carried to the
//        next column.
//    Only straddling partial tables are ever carried forward.
//
// 5. Merging. Partial tables at the same state with the same
//    accumulated log-weight have identical futures, so they are
//    carried as one class with a count.
//
// S is summed directly rather than as 1 - mass(U); the latter
// loses all relative accuracy for small p.
//
// Tie tolerance: tables within a relative 3.45254e-7 of the observed
// probability count as equally probable, as in the other kernels of
// this package.

#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <unordered_map>
#include <vector>

using namespace Rcpp;

namespace {

const double TIE_TOL = 3.45254e-7;
// Accumulated log-weights closer than this are merged into one class.
const double MERGE_TOL = 1e-10;

using RowState = std::vector<int>;   // residual row totals, sorted

struct RowStateHash {
  size_t operator()(const RowState& r) const {
    size_t h = 1469598103934665603ULL;
    for (int v : r) h = (h ^ (size_t)v) * 1099511628211ULL;
    return h;
  }
};

template <class V>
using StateMap = std::unordered_map<RowState, V, RowStateHash>;

struct Extremes { double hi, lo; };

// A group of partial tables at one state with the same accumulated
// log-weight q = -sum log(y!) over the cells placed so far.
struct Class { double q; double log_count; };

double log_add(double a, double b) {
  if (a < b) std::swap(a, b);
  return a + std::log1p(std::exp(b - a));
}

class FisherNetwork {
 public:
  FisherNetwork(const std::vector<int>& rows, const std::vector<int>& cols,
                double log_p_obs)
      : rows_(rows), cols_(cols), extremes_(cols.size()) {
    n_ = 0;
    for (int v : rows_) n_ += v;
    lf_.assign(n_ + 1, 0.0);
    for (int v = 1; v <= n_; ++v) lf_[v] = lf_[v - 1] + std::log((double)v);
    log_k_ = -lf_[n_];
    for (int v : rows_) log_k_ += lf_[v];
    for (int v : cols_) log_k_ += lf_[v];
    log_thresh_ = log_p_obs + std::log1p(TIE_TOL);
  }

  double p_value() {
    const int c = (int)cols_.size();
    RowState start = rows_;
    std::sort(start.begin(), start.end());

    StateMap<std::vector<Class>> current;
    current[start].push_back({0.0, 0.0});
    double p = 0.0;

    // Columns 0..c-2 are filled by enumeration; the last column is
    // then determined, and every class is classified before it.
    for (int col = 0; col < c - 1; ++col) {
      StateMap<std::vector<Class>> next;
      for (auto& entry : current) {
        const RowState& state = entry.first;
        const std::vector<Class>& classes = entry.second;
        for_each_column_fill(state, cols_[col],
            [&](const std::vector<int>& y, double arc) {
          RowState child = state;
          for (size_t i = 0; i < child.size(); ++i) child[i] -= y[i];
          std::sort(child.begin(), child.end());
          const Extremes ext = extremes(col + 1, child);
          const double mass = future_mass(col + 1, child);
          for (const Class& k : classes) {
            const double q = k.q + arc;
            if (log_k_ + q + ext.hi <= log_thresh_) {
              p += std::exp(k.log_count + log_k_ + q + mass);
            } else if (log_k_ + q + ext.lo > log_thresh_) {
              // every completion is more probable than observed
            } else {
              next[child].push_back({q, k.log_count});
            }
          }
        });
      }
      for (auto& entry : next) merge_classes(entry.second);
      current.swap(next);
    }
    return std::min(p, 1.0);
  }

 private:
  std::vector<int> rows_, cols_;
  int n_;
  std::vector<double> lf_;           // lf_[v] = log(v!)
  double log_k_;                     // log(prod r! prod c! / n!)
  double log_thresh_;
  std::vector<StateMap<Extremes>> extremes_;   // memo, per column

  // Calls f(y, arc) for every way to fill one column with total
  // `total` under the residual row totals `state`, where
  // arc = -sum log(y_i!).
  template <class F>
  void for_each_column_fill(const RowState& state, int total, F f) const {
    const int m = (int)state.size();
    std::vector<int> suffix(m + 1, 0);
    for (int i = m - 1; i >= 0; --i) suffix[i] = suffix[i + 1] + state[i];
    std::vector<int> y(m, 0);
    fill_row(0, total, 0.0, state, suffix, y, f);
  }

  template <class F>
  void fill_row(int i, int left, double arc, const RowState& state,
                const std::vector<int>& suffix, std::vector<int>& y,
                F& f) const {
    const int m = (int)state.size();
    if (i == m) {
      if (left == 0) f(y, arc);
      return;
    }
    // Rows below i must be able to absorb what is left.
    const int lo = std::max(0, left - suffix[i + 1]);
    const int hi = std::min(state[i], left);
    for (int v = lo; v <= hi; ++v) {
      y[i] = v;
      fill_row(i + 1, left - v, arc - lf_[v], state, suffix, y, f);
    }
    y[i] = 0;
  }

  // log of the sum over all completions of prod 1/y!, for a state
  // whose next column to fill is `col` (fact 3).
  double future_mass(int col, const RowState& state) const {
    int total = 0;
    double v = 0.0;
    for (int r : state) { total += r; v -= lf_[r]; }
    for (size_t k = col; k < cols_.size(); ++k) v -= lf_[cols_[k]];
    return v + lf_[total];
  }

  // Largest and smallest -sum log(y!) over the completions of a state
  // whose next column to fill is `col` (fact 2), memoized.
  Extremes extremes(int col, const RowState& state) {
    const int c = (int)cols_.size();
    if (col == c - 1) {
      // The last column is determined: it equals the residual rows.
      double v = 0.0;
      for (int r : state) v -= lf_[r];
      return {v, v};
    }
    auto it = extremes_[col].find(state);
    if (it != extremes_[col].end()) return it->second;
    Extremes e{-INFINITY, INFINITY};
    for_each_column_fill(state, cols_[col],
        [&](const std::vector<int>& y, double arc) {
      RowState child = state;
      for (size_t i = 0; i < child.size(); ++i) child[i] -= y[i];
      std::sort(child.begin(), child.end());
      const Extremes sub = extremes(col + 1, child);
      e.hi = std::max(e.hi, arc + sub.hi);
      e.lo = std::min(e.lo, arc + sub.lo);
    });
    extremes_[col][state] = e;
    return e;
  }

  // Fact 5: merge classes whose log-weights agree within MERGE_TOL.
  static void merge_classes(std::vector<Class>& v) {
    std::sort(v.begin(), v.end(),
              [](const Class& a, const Class& b) { return a.q < b.q; });
    size_t out = 0;
    for (size_t i = 0; i < v.size(); ++i) {
      if (out > 0 && v[i].q - v[out - 1].q < MERGE_TOL) {
        v[out - 1].log_count = log_add(v[out - 1].log_count, v[i].log_count);
      } else {
        v[out++] = v[i];
      }
    }
    v.resize(out);
  }
};

}  // namespace

// [[Rcpp::export(name = ".rxc_net_simple_cpp")]]
double rxc_net_simple_cpp(IntegerMatrix dat) {
  // Drop empty rows and columns; they do not change the p-value.
  std::vector<int> rows, cols;
  std::vector<int> keep_r, keep_c;
  for (int i = 0; i < dat.nrow(); ++i) {
    int s = 0;
    for (int j = 0; j < dat.ncol(); ++j) {
      if (dat(i, j) < 0) Rcpp::stop("dat entries must be non-negative");
      s += dat(i, j);
    }
    if (s > 0) { rows.push_back(s); keep_r.push_back(i); }
  }
  for (int j = 0; j < dat.ncol(); ++j) {
    int s = 0;
    for (int i = 0; i < dat.nrow(); ++i) s += dat(i, j);
    if (s > 0) { cols.push_back(s); keep_c.push_back(j); }
  }
  if (rows.size() < 2 || cols.size() < 2) return 1.0;

  int n = 0;
  for (int v : rows) n += v;
  double log_p_obs = -std::lgamma(n + 1.0);
  for (int v : rows) log_p_obs += std::lgamma(v + 1.0);
  for (int v : cols) log_p_obs += std::lgamma(v + 1.0);
  for (int i : keep_r)
    for (int j : keep_c) log_p_obs -= std::lgamma(dat(i, j) + 1.0);

  // The states are vectors over the rows, so put the shorter margin
  // in the rows. Transposing does not change the p-value.
  if (rows.size() > cols.size()) std::swap(rows, cols);

  FisherNetwork net(rows, cols, log_p_obs);
  return net.p_value();
}

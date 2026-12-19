// intr_lean_new.cpp
// Lean kernel with the interrupt check inside fill() (2026-11-25).
//
// rxc_net_bound_lean.cpp
//
// The readable network kernel of rxc_net_bound.cpp (version 4) with
// the same states, bounds and classification, and only the
// bookkeeping changes that a profile showed to matter and that keep
// the code short (docs/rxc_net_bound_profile_2026-11-23.md,
// docs/rxc_net_bound_speedup_study_2026-11-24.md). It has none of the
// tree-style parts of rxc_net_bound2.cpp (version 5): no exact search
// of the last two columns and no settling of column fills in groups.
//
//   1. Class counts are kept on a linear scale, so merging classes
//      adds numbers instead of calling log_add; the cumulative sums
//      over a state's classes stay in log space.
//   2. Each state keeps its classes sorted and combined: the sorted
//      run carried in by a transition is merged into them on arrival
//      (as FEXACT's tree of past path lengths does), so no state
//      sorts its classes.
//   3. The exact two-column bound reads log v from a table, and the
//      general upper bounds are not computed where it replaces them.
//   4. States are stored flat, one array per layer, and no vectors
//      are allocated per state or per fill. The last layer stores no
//      states at all: its future is exact (one column left), so every
//      class is added or dropped on arrival.
//   5. The observed table's weight is read from the kernel's own table
//      of log factorials (log P(obs) - log_k = -sum log(cell!)), and
//      the export does not save R's random number state.
//
//   6. From a C++ review (docs/rxc_net_bound2_cpp_review_2026-11-24.md):
//      margin sums and the key width are computed in 64 bits and
//      over-large totals refused, the table of log factorials is a
//      compensated sum, the binary search is branch-free, and long
//      runs can be interrupted (also inside the enumeration of one
//      column's fills, since 2026-11-25).
//
// The exact fallback of version 4 is dropped: exact extremes change
// the classes carried by under 1% on the classical problems.

#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <unordered_map>
#include <vector>

using namespace Rcpp;

namespace {

const double TIE_TOL = 3.45254e-7;
const double MERGE_TOL = 1e-10;

// q: accumulated log-weight of the partial tables in the class;
// count: their number, on a linear scale.
struct Class { double q; double count; };

struct Future {
  double hi, lo;   // bounds (or exact values) on the future log-weight
  double mass;     // log of the closed-form future mass
};

// log(exp(a) + exp(b)) for finite b; a may be -INFINITY.
double log_add(double a, double b) {
  if (a < b) std::swap(a, b);
  return a + std::log1p(std::exp(b - a));
}

class LeanNetwork {
 public:
  LeanNetwork(const std::vector<int>& rows, const std::vector<int>& cols,
                const IntegerMatrix& dat)
      : built_(cols.size(), 0), reached_(cols.size(), 0),
        classes_(cols.size(), 0), carried_(cols.size(), 0),
        rows_(rows), cols_(cols), m_((int)rows.size()),
        c_((int)cols.size()), layer_key_(cols.size()),
        layer_state_(cols.size()), layer_future_(cols.size()),
        layer_classes_(cols.size()) {
    int n = 0;
    for (int v : rows_) n += v;
    lf_.assign(n + 2, 0.0);
    lg_.assign(n + 2, -INFINITY);
    double sum = 0.0, comp = 0.0;   // compensated running sum of logs
    for (int v = 1; v <= n + 1; ++v) {
      lg_[v] = std::log((double)v);
      const double t = sum + lg_[v];
      comp += (sum - t) + lg_[v];   // sum >= lg_[v] > 0 from v = 3 on
      sum = t;
      lf_[v] = sum + comp;
    }
    fact_.assign(m_ + 1, 1.0);
    for (int v = 1; v <= m_; ++v) fact_[v] = fact_[v - 1] * v;
    log_k_ = -lf_[n];
    for (int v : rows_) log_k_ += lf_[v];
    for (int v : cols_) log_k_ += lf_[v];
    // log P(observed) - log_k_ = -sum log(cell!)
    room_ = std::log1p(TIE_TOL);
    for (int v : dat) room_ -= lf_[v];
    int maxr = *std::max_element(rows_.begin(), rows_.end());
    bits_ = 1;
    while ((int64_t{1} << bits_) <= maxr) ++bits_;
    if (bits_ * m_ > 64) Rcpp::stop("table too large for 64-bit state keys");
    y_.assign(m_, 0);
    child_.assign(m_, 0);
    suffix_.assign(m_ + 1, 0);
    step_.assign(m_, 0);
  }

  double p_value() {
    std::vector<int> start = rows_;
    std::sort(start.begin(), start.end());
    const int root = state_id(0, start.data());
    layer_classes_[0][root].push_back({0.0, 1.0});
    const int last = c_ - 1;

    for (int col = 0; col < last; ++col) {
      for (size_t id = 0; id < layer_classes_[col].size(); ++id) {
        std::vector<Class>& cl = layer_classes_[col][id];
        if (cl.empty()) continue;
        if ((++ticks_ & 1023) == 0) Rcpp::checkUserInterrupt();
        reached_[col] += 1;
        classes_[col] += cl.size();
        cum_.assign(cl.size() + 1, -INFINITY);
        for (size_t k = 0; k < cl.size(); ++k) {
          if (!std::isfinite(cl[k].count))
            Rcpp::stop("class count overflow");
          cum_[k + 1] = log_add(cum_[k],
                                std::log(cl[k].count) + cl[k].q + log_k_);
        }
        // Layer col is not resized while it is processed: new states
        // go to layer col + 1.
        const int* state = &layer_state_[col][id * m_];
        for_each_fill(state, cols_[col], [&](double w, double mult) {
          for (int r = 0; r < m_; ++r) child_[r] = state[r] - y_[r];
          if (col + 1 == last) {
            double v = 0.0;
            for (int r = 0; r < m_; ++r) v -= lf_[child_[r]];
            const Future f = {v, v, v};
            classify(col + 1, f, nullptr, cl, w, mult);
            return;
          }
          std::sort(child_.begin(), child_.end());
          const int cid = state_id(col + 1, child_.data());
          classify(col + 1, layer_future_[col + 1][cid],
                   &layer_classes_[col + 1][cid], cl, w, mult);
        });
        std::vector<Class>().swap(cl);
      }
    }
    return std::min(p_, 1.0);
  }

  // Per layer: states built and reached, classes after merging, and
  // classes carried into the layer.
  std::vector<double> built_, reached_, classes_, carried_;

 private:
  std::vector<int> rows_, cols_;
  int m_, c_, bits_;
  std::vector<double> lf_, lg_, fact_;   // log v!, log v, v!
  double log_k_, room_, p_ = 0.0;
  unsigned ticks_ = 0;   // states processed, for the interrupt check
  unsigned fill_ticks_ = 0;   // calls of fill(), likewise
  // Per layer (next column to fill): key -> id, the states (m_ ints
  // each, ascending), their future bounds, and the classes carried
  // into them.
  std::vector<std::unordered_map<uint64_t, int>> layer_key_;
  std::vector<std::vector<int>> layer_state_;
  std::vector<std::vector<Future>> layer_future_;
  std::vector<std::vector<std::vector<Class>>> layer_classes_;
  // Scratch, reused across states and fills.
  std::vector<int> y_, child_, suffix_, step_;
  std::vector<double> cum_;   // log prefix sums over the classes of the
                              // state being processed, log_k_ included
  std::vector<Class> buf_;

  uint64_t key(const int* s) const {
    uint64_t k = 0;
    for (int i = 0; i < m_; ++i) k = (k << bits_) | (uint64_t)s[i];
    return k;
  }

  int state_id(int col, const int* state) {
    const uint64_t k = key(state);
    auto it = layer_key_[col].find(k);
    if (it != layer_key_[col].end()) return it->second;
    const int id = (int)layer_future_[col].size();
    layer_key_[col].emplace(k, id);
    layer_state_[col].insert(layer_state_[col].end(), state, state + m_);
    layer_future_[col].push_back(future_bounds(col, state));
    layer_classes_[col].emplace_back();
    built_[col] += 1;
    return id;
  }

  // Splits the classes at one transition into S (added), outside S
  // (dropped) and undecided (carried into dst), using the child's
  // future f. With an exact future (dst null) nothing is undecided.
  void classify(int ccol, const Future& f, std::vector<Class>* dst,
                const std::vector<Class>& cl, double w, double mult) {
    const size_t s_end = upper_q(cl, room_ - w - f.hi);
    const size_t u_beg = dst ? upper_q(cl, room_ - w - f.lo) : s_end;
    if (s_end > 0) p_ += mult * std::exp(cum_[s_end] + w + f.mass);
    if (u_beg > s_end) {
      merge_run(*dst, cl, s_end, u_beg, w, mult);
      carried_[ccol] += u_beg - s_end;
    }
  }

  // Bounds on the future of a state r (ascending) with columns col..
  // left; see rxc_net_bound.cpp for their derivation.
  Future future_bounds(int col, const int* r) {
    Future f;
    int total = 0;
    double mass = 0.0;
    for (int i = 0; i < m_; ++i) { total += r[i]; mass -= lf_[r[i]]; }
    for (int j = col; j < c_; ++j) mass -= lf_[cols_[j]];
    f.mass = mass + lf_[total];
    const int k = c_ - col;   // at least 2: the last layer is not stored
    if (k == 2) {
      f.hi = two_column_max(r, cols_[col]);
    } else {
      double up_a = 0.0;
      for (int j = col; j < c_; ++j) up_a += water_fill(cols_[j], r);
      double up_b = 0.0;
      for (int i = 0; i < m_; ++i) up_b += even_split(r[i], k);
      f.hi = std::min(up_a, up_b);
    }
    double lo_a = 0.0, lo_b = 0.0;
    for (int j = col; j < c_; ++j) lo_a -= concentrate(cols_[j], r, m_);
    for (int i = 0; i < m_; ++i)
      lo_b -= concentrate(r[i], &cols_[col], k);
    f.lo = std::max(lo_a, lo_b);
    return f;
  }

  // max of -sum log(y_t!) with sum y_t = total, 0 <= y_t <= caps_t
  // (caps ascending): saturate small caps, split the rest evenly.
  double water_fill(int total, const int* caps) const {
    double v = 0.0;
    int rem = total;
    for (int t = 0; t < m_; ++t) {
      const int left = m_ - t;
      const int level = rem / left;
      if (caps[t] <= level) {
        v -= lf_[caps[t]];
        rem -= caps[t];
      } else {
        const int extra = rem % left;
        return v - (double)(left - extra) * lf_[level] -
               (double)extra * lf_[level + 1];
      }
    }
    return rem == 0 ? v : -INFINITY;
  }

  double even_split(int total, int k) const {
    const int base = total / k, extra = total % k;
    return -((double)(k - extra) * lf_[base] + (double)extra * lf_[base + 1]);
  }

  // max of sum log(y_t!) with sum y_t = total, 0 <= y_t <= caps_t
  // (q caps, ascending): fill the largest caps first.
  double concentrate(int total, const int* caps, int q) const {
    double v = 0.0;
    int rem = total;
    for (int t = q - 1; t >= 0; --t) {
      const int take = std::min(caps[t], rem);
      v += lf_[take];
      rem -= take;
      if (rem == 0) break;
    }
    return v;
  }

  // Exact max of sum_i [-log(y_i!) - log((r_i - y_i)!)] with
  // sum y_i = a: separable and concave, so greedy over increments.
  double two_column_max(const int* r, int a) {
    double v = 0.0;
    for (int i = 0; i < m_; ++i) v -= lf_[r[i]];
    std::fill(step_.begin(), step_.end(), 0);
    for (int s = 0; s < a; ++s) {
      int best = -1;
      double best_inc = -INFINITY;
      for (int i = 0; i < m_; ++i) {
        if (step_[i] >= r[i]) continue;
        const double inc = lg_[r[i] - step_[i]] - lg_[step_[i] + 1];
        if (inc > best_inc) { best_inc = inc; best = i; }
      }
      v += best_inc;
      ++step_[best];
    }
    return v;
  }

  // Calls f(w, mult) for every fill y_ of one column, up to
  // symmetry among rows with equal residual totals; mult is the
  // number of fills the representative y_ stands for.
  template <class F>
  void for_each_fill(const int* state, int total, F f) {
    suffix_[m_] = 0;
    for (int i = m_ - 1; i >= 0; --i) suffix_[i] = suffix_[i + 1] + state[i];
    fill(0, total, 0.0, state, f);
  }

  template <class F>
  void fill(int i, int left, double w, const int* state, F& f) {
    // One column can have tens of millions of fills on a table with
    // large totals, so the check between states is not enough.
    if ((++fill_ticks_ & 0xFFFF) == 0) Rcpp::checkUserInterrupt();
    if (i == m_) {
      if (left == 0) f(w, multiplicity(state));
      return;
    }
    const int lo = std::max(0, left - suffix_[i + 1]);
    int hi = std::min(state[i], left);
    if (i > 0 && state[i] == state[i - 1]) hi = std::min(hi, y_[i - 1]);
    for (int v = lo; v <= hi; ++v) {
      y_[i] = v;
      fill(i + 1, left - v, w - lf_[v], state, f);
    }
  }

  // Per group of rows with equal residual totals, g! / prod(run!),
  // where the runs are the rows of the group with equal y.
  double multiplicity(const int* state) const {
    double num = 1.0, den = 1.0;
    int g = 1, run = 1;
    for (int i = 1; i <= m_; ++i) {
      const bool same_group = i < m_ && state[i] == state[i - 1];
      if (same_group && y_[i] == y_[i - 1]) ++run;
      else { den *= fact_[run]; run = 1; }
      if (same_group) ++g;
      else { num *= fact_[g]; g = 1; }
    }
    return num / den;   // an integer, exact while num < 2^53
  }

  // Number of classes with q <= cut (cl is sorted by q), by a binary
  // search without data-dependent branches.
  static size_t upper_q(const std::vector<Class>& cl, double cut) {
    const Class* base = cl.data();
    size_t n = cl.size();
    while (n > 1) {
      const size_t half = n / 2;
      base += (base[half - 1].q <= cut) ? half : 0;
      n -= half;
    }
    return (base - cl.data()) + (n == 1 && base->q <= cut);
  }

  // Merges the run cl[b, e), shifted by w and scaled by mult, into
  // the sorted classes v, combining classes whose q differ by less
  // than MERGE_TOL from the first of their group.
  void merge_run(std::vector<Class>& v, const std::vector<Class>& cl,
                 size_t b, size_t e, double w, double mult) {
    buf_.clear();
    size_t a = 0;
    while (a < v.size() || b < e) {
      Class x;
      if (b == e || (a < v.size() && v[a].q <= cl[b].q + w)) x = v[a++];
      else { x = {cl[b].q + w, cl[b].count * mult}; ++b; }
      if (!buf_.empty() && x.q - buf_.back().q < MERGE_TOL)
        buf_.back().count += x.count;
      else
        buf_.push_back(x);
    }
    v.swap(buf_);
  }
};

// Nonzero margins of dat, the shorter set as rows, columns ascending;
// returns false when the test is trivial (fewer than two nonzero
// rows or columns).
bool margins(const IntegerMatrix& dat, std::vector<int>& rows,
             std::vector<int>& cols) {
  int64_t n = 0;
  for (int i = 0; i < dat.nrow(); ++i) {
    int64_t s = 0;
    for (int j = 0; j < dat.ncol(); ++j) {
      if (dat(i, j) == NA_INTEGER) Rcpp::stop("dat must not contain NA");
      if (dat(i, j) < 0) Rcpp::stop("dat entries must be non-negative");
      s += dat(i, j);
    }
    n += s;
    if (n > INT_MAX - 2) Rcpp::stop("table total too large");
    if (s > 0) rows.push_back((int)s);
  }
  for (int j = 0; j < dat.ncol(); ++j) {
    int s = 0;   // at most n, which fits
    for (int i = 0; i < dat.nrow(); ++i) s += dat(i, j);
    if (s > 0) cols.push_back(s);
  }
  if (rows.size() < 2 || cols.size() < 2) return false;
  if (rows.size() > cols.size()) std::swap(rows, cols);
  std::sort(cols.begin(), cols.end());
  return true;
}

}  // namespace

// With stats = TRUE, returns a list: the p-value and, per layer, the
// states built and reached, classes after merging and classes
// carried in (the last layer stores no states, so its counts are 0).
// [[Rcpp::export(name = "intr_lean_new", rng = false)]]
SEXP intr_lean_new_cpp(IntegerMatrix dat, bool stats = false) {
  std::vector<int> rows, cols;
  if (!margins(dat, rows, cols))
    return stats ? (SEXP)List::create(_["p"] = 1.0) : wrap(1.0);
  LeanNetwork net(rows, cols, dat);
  const double p = net.p_value();
  if (!stats) return wrap(p);
  return List::create(_["p"] = p,
    _["layers"] = DataFrame::create(
      _["built"] = net.built_, _["reached"] = net.reached_,
      _["classes"] = net.classes_, _["carried"] = net.carried_));
}

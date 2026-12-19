// Option 2 of the hybrid sketch (experiment, not in src/): stage 6
// of version 5 with a tree-style finish for the last two columns.
// When a state has two columns left, its fills are no longer
// enumerated one by one. A backward pass over the residual rows gives
// the exact largest and smallest completion log-weight for every
// (row, remaining budget), as in the last-column solver of
// rxc_tree_dp.cpp, and a depth-first search over the rows of the
// second-to-last column stops at the first node where no class of
// the state is undecided: the classes then split into those counted
// for every completion below the node and those counted for none,
// and the node adds the counted classes' prefix sum times the
// subtree's closed-form mass (Vandermonde's convolution). The search
// enumerates full fills, not fills up to symmetry, so that the
// closed-form masses apply. Export v5_s7.
// Folded into src/rxc_net_bound2.cpp as change 6; the final file
// differs only in its header, the export name, and classify taking
// its destination by reference (the null case is gone).
//
// rxc_net_bound2.cpp
//
// Fifth version of the readable network kernel: version 4
// (rxc_net_bound.cpp) with the same states, bounds and
// classification, changed only where a profile
// (docs/rxc_net_bound_profile_2026-11-23.md) found the time:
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
//   5. State keys are found in a flat open-addressing table instead
//      of std::unordered_map.
//
// The exact fallback of version 4 is dropped: the profile found that
// exact extremes change the classes carried by under 1% on the
// classical problems.

#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

using namespace Rcpp;

namespace {

const double TIE_TOL = 3.45254e-7;
const double MERGE_TOL = 1e-10;

// count: number of tables (paths) in the class, on a linear scale.
struct Class { double q; double count; };

struct Future {
  double hi, lo;   // bounds (or exact values) on the future log-weight
  double mass;     // log of the closed-form future mass
};

double log_add(double a, double b) {
  if (a == -INFINITY) return b;
  if (b == -INFINITY) return a;
  if (a < b) std::swap(a, b);
  return a + std::log1p(std::exp(b - a));
}

// State key -> id, by open addressing with linear probing in a
// power-of-two table kept at most half full.
struct KeyTable {
  std::vector<uint64_t> keys;
  std::vector<int> ids;
  size_t n = 0;

  // The id of key k, or next_id (recorded for k) if k is new.
  int find_or_add(uint64_t k, int next_id) {
    if (2 * (n + 1) > ids.size()) grow();
    const size_t mask = ids.size() - 1;
    size_t h = slot(k, mask);
    for (; ids[h] >= 0; h = (h + 1) & mask)
      if (keys[h] == k) return ids[h];
    keys[h] = k;
    ids[h] = next_id;
    ++n;
    return next_id;
  }

  static size_t slot(uint64_t k, size_t mask) {
    k *= 0x9E3779B97F4A7C15ULL;
    return (size_t)(k ^ (k >> 32)) & mask;
  }

  void grow() {
    std::vector<uint64_t> old_keys;
    std::vector<int> old_ids;
    old_keys.swap(keys);
    old_ids.swap(ids);
    keys.assign(std::max<size_t>(64, 2 * old_ids.size()), 0);
    ids.assign(keys.size(), -1);
    const size_t mask = ids.size() - 1;
    for (size_t i = 0; i < old_ids.size(); ++i) {
      if (old_ids[i] < 0) continue;
      size_t h = slot(old_keys[i], mask);
      while (ids[h] >= 0) h = (h + 1) & mask;
      keys[h] = old_keys[i];
      ids[h] = old_ids[i];
    }
  }
};

class BoundNetwork2 {
 public:
  BoundNetwork2(const std::vector<int>& rows, const std::vector<int>& cols,
                double log_p_obs)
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
    for (int v = 1; v <= n + 1; ++v) {
      lg_[v] = std::log((double)v);
      lf_[v] = lf_[v - 1] + lg_[v];
    }
    fact_.assign(m_ + 1, 1.0);
    for (int v = 1; v <= m_; ++v) fact_[v] = fact_[v - 1] * v;
    log_k_ = -lf_[n];
    for (int v : rows_) log_k_ += lf_[v];
    for (int v : cols_) log_k_ += lf_[v];
    room_ = log_p_obs + std::log1p(TIE_TOL) - log_k_;
    int maxr = *std::max_element(rows_.begin(), rows_.end());
    bits_ = 1;
    while ((1 << bits_) <= maxr) ++bits_;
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
    double p = 0.0;
    const int last = c_ - 1;

    for (int col = 0; col < last; ++col) {
      for (size_t id = 0; id < layer_classes_[col].size(); ++id) {
        std::vector<Class>& cl = layer_classes_[col][id];
        if (cl.empty()) continue;
        reached_[col] += 1;
        classes_[col] += cl.size();
        cum_.assign(cl.size() + 1, -INFINITY);
        for (size_t k = 0; k < cl.size(); ++k) {
          if (!std::isfinite(cl[k].count))
            Rcpp::stop("class count overflow");
          cum_[k + 1] = log_add(cum_[k], std::log(cl[k].count) + cl[k].q);
        }
        // Layer col is not resized while it is processed: new states
        // go to layer col + 1.
        const int* state = &layer_state_[col][id * m_];
        if (col + 1 == last) {
          two_column_finish(state, cols_[col], cl, p);
          std::vector<Class>().swap(cl);
          continue;
        }
        for_each_fill(state, cols_[col],
            [&](double w, double mult, double log_mult) {
          for (int r = 0; r < m_; ++r) child_[r] = state[r] - y_[r];
          std::sort(child_.begin(), child_.end());
          const int cid = state_id(col + 1, child_.data());
          classify(col + 1, layer_future_[col + 1][cid],
                   &layer_classes_[col + 1][cid], cl, w, mult, log_mult, p);
        });
        std::vector<Class>().swap(cl);
      }
    }
    return std::min(p, 1.0);
  }

  // Per layer: states built and reached, classes after merging, and
  // classes carried into the layer.
  std::vector<double> built_, reached_, classes_, carried_;

 private:
  std::vector<int> rows_, cols_;
  int m_, c_, bits_;
  std::vector<double> lf_, lg_, fact_;   // log v!, log v, v!
  double log_k_, room_;
  // Per layer (next column to fill): key -> id, the states (m_ ints
  // each, ascending), their future bounds, and the classes carried
  // into them.
  std::vector<KeyTable> layer_key_;
  std::vector<std::vector<int>> layer_state_;
  std::vector<std::vector<Future>> layer_future_;
  std::vector<std::vector<std::vector<Class>>> layer_classes_;
  // Scratch, reused across states and fills.
  std::vector<int> y_, child_, suffix_, step_;
  std::vector<double> cum_;
  std::vector<double> hi_, lo_, lmass_, sumlf_;   // two_column_finish
  int width_ = 0;
  std::vector<Class> buf_;

  uint64_t key(const int* s) const {
    uint64_t k = 0;
    for (int i = 0; i < m_; ++i) k = (k << bits_) | (uint64_t)s[i];
    return k;
  }

  int state_id(int col, const int* state) {
    const int id = layer_key_[col].find_or_add(key(state),
                                               (int)layer_future_[col].size());
    if (id < (int)layer_future_[col].size()) return id;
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
                const std::vector<Class>& cl, double w, double mult,
                double log_mult, double& p) {
    const size_t s_end = upper_q(cl, room_ - w - f.hi);
    const size_t u_beg = dst ? upper_q(cl, room_ - w - f.lo) : s_end;
    if (s_end > 0)
      p += std::exp(cum_[s_end] + log_k_ + w + log_mult + f.mass);
    if (u_beg > s_end) merge_run(*dst, cl, s_end, u_beg, w, mult);
    carried_[ccol] += u_beg - s_end;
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
    const int k = c_ - col;
    if (k == 1) {
      double v = 0.0;
      for (int i = 0; i < m_; ++i) v -= lf_[r[i]];
      f.hi = f.lo = v;
      return f;
    }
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

  // Calls f(w, mult, log_mult) for every fill y_ of one column, up to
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
    if (i == m_) {
      if (left == 0) {
        double mult, log_mult;
        multiplicity(state, mult, log_mult);
        f(w, mult, log_mult);
      }
      return;
    }
    const int lo = std::max(0, left - suffix_[i + 1]);
    int hi = std::min(state[i], left);
    if (i > 0 && state[i] == state[i - 1]) hi = std::min(hi, y_[i - 1]);
    for (int v = lo; v <= hi; ++v) {
      y_[i] = v;
      fill(i + 1, left - v, w - lf_[v], state, f);
    }
    y_[i] = 0;
  }

  // Per group of rows with equal residual totals, g! / prod(run!),
  // where the runs are the rows of the group with equal y.
  void multiplicity(const int* state, double& mult, double& log_mult) const {
    double v = 0.0, num = 1.0, den = 1.0;
    int g = 1, run = 1;
    for (int i = 1; i <= m_; ++i) {
      const bool same_group = i < m_ && state[i] == state[i - 1];
      if (same_group && y_[i] == y_[i - 1]) ++run;
      else { v -= lf_[run]; den *= fact_[run]; run = 1; }
      if (same_group) ++g;
      else { v += lf_[g]; num *= fact_[g]; g = 1; }
    }
    mult = num / den;   // an integer, exact while num < 2^53
    log_mult = v;
  }

  // Last two columns of a state r with a units in the first of them.
  // hi_, lo_: exact max and min over rows k.. of
  // sum_i h_i(y_i), h_i(y) = -log y! - log (r_i - y)!, with
  // sum_i y_i = b; lmass_: log of sum over those completions of
  // exp(sum_i h_i(y_i)), which is log C(R_k, b) - sum_{i >= k} log r_i!.
  void two_column_finish(const int* r, int a, const std::vector<Class>& cl,
                         double& p) {
    const int w = a + 1;
    width_ = w;
    suffix_[m_] = 0;
    sumlf_.assign(m_ + 1, 0.0);
    for (int i = m_ - 1; i >= 0; --i) {
      suffix_[i] = suffix_[i + 1] + r[i];
      sumlf_[i] = sumlf_[i + 1] + lf_[r[i]];
    }
    hi_.assign((m_ + 1) * w, -INFINITY);
    lo_.assign((m_ + 1) * w, INFINITY);
    lmass_.assign((m_ + 1) * w, -INFINITY);
    hi_[m_ * w] = lo_[m_ * w] = lmass_[m_ * w] = 0.0;
    for (int k = m_ - 1; k >= 0; --k) {
      const int bmax = std::min(a, suffix_[k]);
      for (int b = std::max(0, a - (suffix_[0] - suffix_[k])); b <= bmax;
           ++b) {
        double vh = -INFINITY, vl = INFINITY;
        const int ylo = std::max(0, b - suffix_[k + 1]);
        const int yhi = std::min(r[k], b);
        for (int y = ylo; y <= yhi; ++y) {
          const double h = -lf_[y] - lf_[r[k] - y];
          vh = std::max(vh, h + hi_[(k + 1) * w + b - y]);
          vl = std::min(vl, h + lo_[(k + 1) * w + b - y]);
        }
        hi_[k * w + b] = vh;
        lo_[k * w + b] = vl;
        lmass_[k * w + b] = lf_[suffix_[k]] - lf_[b] - lf_[suffix_[k] - b] -
                            sumlf_[k];
      }
    }
    finish_dfs(r, 0, a, 0.0, cl, p);
  }

  void finish_dfs(const int* r, int k, int b, double past,
                  const std::vector<Class>& cl, double& p) {
    const int w = width_;
    const size_t s = upper_q(cl, room_ - past - hi_[k * w + b]);
    const size_t u = upper_q(cl, room_ - past - lo_[k * w + b]);
    if (s == u) {
      if (s > 0) p += std::exp(cum_[s] + log_k_ + past + lmass_[k * w + b]);
      return;
    }
    const int ylo = std::max(0, b - suffix_[k + 1]);
    const int yhi = std::min(r[k], b);
    for (int y = ylo; y <= yhi; ++y)
      finish_dfs(r, k + 1, b - y, past - lf_[y] - lf_[r[k] - y], cl, p);
  }

  static size_t upper_q(const std::vector<Class>& cl, double cut) {
    return std::upper_bound(cl.begin(), cl.end(), cut,
        [](double v, const Class& k) { return v < k.q; }) - cl.begin();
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

// Nonzero margins of dat (the shorter as rows, columns ascending)
// and the log probability of dat; returns false when the test is
// trivial (fewer than two nonzero rows or columns).
bool margins(const IntegerMatrix& dat, std::vector<int>& rows,
             std::vector<int>& cols, double& log_p_obs) {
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
  if (rows.size() < 2 || cols.size() < 2) return false;
  int n = 0;
  for (int v : rows) n += v;
  log_p_obs = -std::lgamma(n + 1.0);
  for (int v : rows) log_p_obs += std::lgamma(v + 1.0);
  for (int v : cols) log_p_obs += std::lgamma(v + 1.0);
  for (int i : keep_r)
    for (int j : keep_c) log_p_obs -= std::lgamma(dat(i, j) + 1.0);
  if (rows.size() > cols.size()) std::swap(rows, cols);
  std::sort(cols.begin(), cols.end());
  return true;
}

}  // namespace

// With stats = TRUE, returns a list: the p-value and, per layer, the
// states built and reached, classes after merging and classes
// carried in (the last layer stores no states, so its counts are 0).
// [[Rcpp::export(name = "v5_s7")]]
SEXP rxc_net_bound2_cpp(IntegerMatrix dat, bool stats = false) {
  std::vector<int> rows, cols;
  double log_p_obs = 0.0;
  if (!margins(dat, rows, cols, log_p_obs))
    return stats ? (SEXP)List::create(_["p"] = 1.0) : wrap(1.0);
  BoundNetwork2 net(rows, cols, log_p_obs);
  const double p = net.p_value();
  if (!stats) return wrap(p);
  return List::create(_["p"] = p,
    _["layers"] = DataFrame::create(
      _["built"] = net.built_, _["reached"] = net.reached_,
      _["classes"] = net.classes_, _["carried"] = net.carried_));
}

// Snapshot of src/rxc_net_bound2.cpp after change 3 of 4 (see
// the header list), export v5_s3; used to time the changes
// one at a time.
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
//   2. The classes arriving at a state are merged as the sorted runs
//      they arrive in, instead of being sorted afresh.
//   3. The exact two-column bound reads log v from a table, and the
//      general upper bounds are not computed where it replaces them.
//
// The exact fallback of version 4 is dropped: the profile found that
// exact extremes change the classes carried by under 1% on the
// classical problems.

#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <functional>
#include <unordered_map>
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

class BoundNetwork2 {
 public:
  BoundNetwork2(const std::vector<int>& rows, const std::vector<int>& cols,
                double log_p_obs)
      : rows_(rows), cols_(cols), m_((int)rows.size()),
        c_((int)cols.size()), layer_key_(cols.size()),
        layer_state_(cols.size()), layer_future_(cols.size()),
        layer_classes_(cols.size()), built_(cols.size(), 0),
        reached_(cols.size(), 0), classes_(cols.size(), 0),
        carried_(cols.size(), 0) {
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
  }

  double p_value() {
    std::vector<int> start = rows_;
    std::sort(start.begin(), start.end());
    const int root = state_id(0, start);
    layer_classes_[0][root].push_back({0.0, 1.0});
    double p = 0.0;
    std::vector<int> y(m_), child(m_);

    for (int col = 0; col < c_ - 1; ++col) {
      for (size_t id = 0; id < layer_state_[col].size(); ++id) {
        std::vector<Class>& cl = layer_classes_[col][id];
        if (cl.empty()) continue;
        merge_classes(cl);
        reached_[col] += 1;
        classes_[col] += cl.size();
        std::vector<double> cum(cl.size() + 1, -INFINITY);
        for (size_t k = 0; k < cl.size(); ++k) {
          if (!std::isfinite(cl[k].count))
            Rcpp::stop("class count overflow");
          cum[k + 1] = log_add(cum[k], std::log(cl[k].count) + cl[k].q);
        }
        const std::vector<int> state = layer_state_[col][id];
        for_each_fill(state, cols_[col], y,
            [&](double w, double mult, double log_mult) {
          for (int r = 0; r < m_; ++r) child[r] = state[r] - y[r];
          std::sort(child.begin(), child.end());
          const int cid = state_id(col + 1, child);
          classify(col + 1, cid, cl, cum, w, mult, log_mult, p);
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
  std::vector<std::unordered_map<uint64_t, int>> layer_key_;
  std::vector<std::vector<std::vector<int>>> layer_state_;
  std::vector<std::vector<Future>> layer_future_;
  std::vector<std::vector<std::vector<Class>>> layer_classes_;
  std::vector<Class> buf_;              // scratch for merge_classes
  std::vector<size_t> starts_, next_;

  uint64_t key(const std::vector<int>& s) const {
    uint64_t k = 0;
    for (int v : s) k = (k << bits_) | (uint64_t)v;
    return k;
  }

  int state_id(int col, const std::vector<int>& state) {
    const uint64_t k = key(state);
    auto it = layer_key_[col].find(k);
    if (it != layer_key_[col].end()) return it->second;
    const int id = (int)layer_state_[col].size();
    layer_key_[col][k] = id;
    layer_state_[col].push_back(state);
    layer_future_[col].push_back(future_bounds(col, state));
    layer_classes_[col].emplace_back();
    built_[col] += 1;
    return id;
  }

  void classify(int ccol, int cid, const std::vector<Class>& cl,
                const std::vector<double>& cum, double w, double mult,
                double log_mult, double& p) {
    const Future& f = layer_future_[ccol][cid];
    const size_t s_end = upper_q(cl, room_ - w - f.hi);
    const size_t u_beg = upper_q(cl, room_ - w - f.lo);
    if (s_end > 0)
      p += std::exp(cum[s_end] + log_k_ + w + log_mult + f.mass);
    std::vector<Class>& dst = layer_classes_[ccol][cid];
    for (size_t k = s_end; k < u_beg; ++k)
      dst.push_back({cl[k].q + w, cl[k].count * mult});
    carried_[ccol] += u_beg - s_end;
  }

  Future future_bounds(int col, const std::vector<int>& r) const {
    Future f;
    int total = 0;
    double mass = 0.0;
    for (int v : r) { total += v; mass -= lf_[v]; }
    for (int j = col; j < c_; ++j) mass -= lf_[cols_[j]];
    f.mass = mass + lf_[total];
    const int k = c_ - col;
    if (k == 1) {
      double v = 0.0;
      for (int x : r) v -= lf_[x];
      f.hi = f.lo = v;
      return f;
    }
    if (k == 2) {
      f.hi = two_column_max(r, cols_[col]);
    } else {
      double up_a = 0.0;
      for (int j = col; j < c_; ++j) up_a += water_fill(cols_[j], r);
      double up_b = 0.0;
      for (int x : r) up_b += even_split(x, k);
      f.hi = std::min(up_a, up_b);
    }
    std::vector<int> rem_cols(cols_.begin() + col, cols_.end());
    double lo_a = 0.0, lo_b = 0.0;
    for (int j = col; j < c_; ++j) lo_a -= concentrate(cols_[j], r);
    for (int x : r) lo_b -= concentrate(x, rem_cols);
    f.lo = std::max(lo_a, lo_b);
    return f;
  }

  double water_fill(int total, const std::vector<int>& caps) const {
    const int q = (int)caps.size();
    double v = 0.0;
    int rem = total;
    for (int t = 0; t < q; ++t) {
      const int left = q - t;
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

  double concentrate(int total, std::vector<int> caps) const {
    std::sort(caps.begin(), caps.end(), std::greater<int>());
    double v = 0.0;
    int rem = total;
    for (int cap : caps) {
      const int take = std::min(cap, rem);
      v += lf_[take];
      rem -= take;
      if (rem == 0) break;
    }
    return v;
  }

  double two_column_max(const std::vector<int>& r, int a) const {
    double v = 0.0;
    for (int x : r) v -= lf_[x];
    std::vector<int> t(m_, 0);
    for (int step = 0; step < a; ++step) {
      int best = -1;
      double best_inc = -INFINITY;
      for (int i = 0; i < m_; ++i) {
        if (t[i] >= r[i]) continue;
        const double inc = lg_[r[i] - t[i]] - lg_[t[i] + 1];
        if (inc > best_inc) { best_inc = inc; best = i; }
      }
      v += best_inc;
      ++t[best];
    }
    return v;
  }

  // Calls f(w, mult, log_mult) for every fill y of one column, up to
  // symmetry among rows with equal residual totals; mult is the
  // number of fills the representative y stands for.
  template <class F>
  void for_each_fill(const std::vector<int>& state, int total,
                     std::vector<int>& y, F f) const {
    std::vector<int> suffix(m_ + 1, 0);
    for (int i = m_ - 1; i >= 0; --i) suffix[i] = suffix[i + 1] + state[i];
    fill(0, total, 0.0, state, suffix, y, f);
  }

  template <class F>
  void fill(int i, int left, double w, const std::vector<int>& state,
            const std::vector<int>& suffix, std::vector<int>& y,
            F& f) const {
    if (i == m_) {
      if (left == 0) {
        double mult, log_mult;
        multiplicity(state, y, mult, log_mult);
        f(w, mult, log_mult);
      }
      return;
    }
    const int lo = std::max(0, left - suffix[i + 1]);
    int hi = std::min(state[i], left);
    if (i > 0 && state[i] == state[i - 1]) hi = std::min(hi, y[i - 1]);
    for (int v = lo; v <= hi; ++v) {
      y[i] = v;
      fill(i + 1, left - v, w - lf_[v], state, suffix, y, f);
    }
    y[i] = 0;
  }

  // Per group of rows with equal residual totals, g! / prod(run!),
  // where the runs are the rows of the group with equal y.
  void multiplicity(const std::vector<int>& state, const std::vector<int>& y,
                    double& mult, double& log_mult) const {
    double v = 0.0, u = 1.0;
    int g = 1, run = 1;
    for (int i = 1; i <= m_; ++i) {
      const bool same_group = i < m_ && state[i] == state[i - 1];
      if (same_group && y[i] == y[i - 1]) ++run;
      else { v -= lf_[run]; u /= fact_[run]; run = 1; }
      if (same_group) ++g;
      else { v += lf_[g]; u *= fact_[g]; g = 1; }
    }
    mult = u;
    log_mult = v;
  }

  static size_t upper_q(const std::vector<Class>& cl, double cut) {
    return std::upper_bound(cl.begin(), cl.end(), cut,
        [](double v, const Class& k) { return v < k.q; }) - cl.begin();
  }

  // Each transition appends a sorted run of classes to its child, so
  // the classes of a state are a sequence of sorted runs. They are
  // merged pairwise (a natural merge sort: a run ends where q
  // decreases), then classes with equal q are combined.
  void merge_classes(std::vector<Class>& v) {
    const auto by_q = [](const Class& a, const Class& b) { return a.q < b.q; };
    const size_t n = v.size();
    starts_.assign(1, 0);
    for (size_t i = 1; i < n; ++i)
      if (v[i].q < v[i - 1].q) starts_.push_back(i);
    starts_.push_back(n);
    buf_.resize(n);
    while (starts_.size() > 2) {
      next_.clear();
      size_t r = 0;
      for (; r + 2 < starts_.size(); r += 2) {
        std::merge(v.begin() + starts_[r], v.begin() + starts_[r + 1],
                   v.begin() + starts_[r + 1], v.begin() + starts_[r + 2],
                   buf_.begin() + starts_[r], by_q);
        next_.push_back(starts_[r]);
      }
      if (r + 1 < starts_.size()) {
        std::copy(v.begin() + starts_[r], v.begin() + starts_[r + 1],
                  buf_.begin() + starts_[r]);
        next_.push_back(starts_[r]);
      }
      next_.push_back(n);
      v.swap(buf_);
      starts_.swap(next_);
    }
    size_t out = 0;
    for (size_t i = 0; i < v.size(); ++i) {
      if (out > 0 && v[i].q - v[out - 1].q < MERGE_TOL)
        v[out - 1].count += v[i].count;
      else
        v[out++] = v[i];
    }
    v.resize(out);
  }
};

std::vector<int> margins(const IntegerMatrix& dat, std::vector<int>& rows,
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
  if (rows.size() < 2 || cols.size() < 2) return {};
  int n = 0;
  for (int v : rows) n += v;
  log_p_obs = -std::lgamma(n + 1.0);
  for (int v : rows) log_p_obs += std::lgamma(v + 1.0);
  for (int v : cols) log_p_obs += std::lgamma(v + 1.0);
  for (int i : keep_r)
    for (int j : keep_c) log_p_obs -= std::lgamma(dat(i, j) + 1.0);
  if (rows.size() > cols.size()) std::swap(rows, cols);
  std::sort(cols.begin(), cols.end());
  return rows;
}

}  // namespace

// [[Rcpp::export(name = "v5_s3")]]
SEXP rxc_net_bound2_cpp(IntegerMatrix dat, bool stats = false) {
  std::vector<int> rows, cols;
  double log_p_obs = 0.0;
  if (margins(dat, rows, cols, log_p_obs).empty())
    return stats ? (SEXP)List::create(_["p"] = 1.0) : wrap(1.0);
  BoundNetwork2 net(rows, cols, log_p_obs);
  const double p = net.p_value();
  if (!stats) return wrap(p);
  return List::create(_["p"] = p,
    _["layers"] = DataFrame::create(
      _["built"] = net.built_, _["reached"] = net.reached_,
      _["classes"] = net.classes_, _["carried"] = net.carried_));
}

// Profiling copy of src/rxc_net_bound.cpp with per-layer work
// counters and an exact-extremes oracle; export v4_count(dat, oracle).
//
// rxc_net_bound.cpp
//
// Fourth version of the readable network kernel (see
// rxc_net_simple.cpp for the algorithm, rxc_net_fast.cpp for the
// third version). Version 3 builds the whole state graph first, to
// get exact extremes for every state, although the forward pass
// reaches only some of them. This version builds a state only when
// a class is carried into it, and classifies transitions with cheap
// bounds on the child's future instead of exact extremes.
//
// Bounds on the future log-weight -sum log(y!) of a state with
// residual rows r and remaining columns c':
//   upper: the smaller of
//     (a) per column, the best split of c'_j over the rows with
//         caps r_i (capped water-filling; drops the row totals), and
//     (b) per row, the even split of r_i over the remaining columns
//         (drops the column totals);
//     exact when two columns remain: the m x 2 greedy of the
//     companion papers.
//   lower: the larger of the two concentration bounds, per column
//     (fill the largest row caps first) and per row (fill the
//     largest column totals first).
// Both relaxations only enlarge the feasible set, so the bounds are
// valid, and a valid bound never changes the p-value: a looser bound
// only carries more classes forward.
//
// Option `exact_fallback`: when the bounds leave some class at a
// transition undecided, compute the child's exact extremes
// (memoized backward induction, as in version 1) and reclassify.
//
// Kept from version 3: packed 64-bit state keys, fills enumerated up
// to symmetry among rows with equal residual totals, columns in
// ascending order, shorter margin as rows.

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

struct Class { double q; double log_count; };

struct Future {
  double hi, lo;   // bounds (or exact values) on the future log-weight
  double mass;     // log of the closed-form future mass
  bool exact;
};

double log_add(double a, double b) {
  if (a == -INFINITY) return b;
  if (b == -INFINITY) return a;
  if (a < b) std::swap(a, b);
  return a + std::log1p(std::exp(b - a));
}

class BoundNetwork {
 public:
  BoundNetwork(const std::vector<int>& rows, const std::vector<int>& cols,
               double log_p_obs, bool exact_fallback)
      : rows_(rows), cols_(cols), m_((int)rows.size()),
        c_((int)cols.size()), exact_fallback_(exact_fallback),
        layer_key_(cols.size()), layer_state_(cols.size()),
        layer_future_(cols.size()), layer_classes_(cols.size()),
        exact_memo_(cols.size()) {
    int n = 0;
    for (int v : rows_) n += v;
    lf_.assign(n + 2, 0.0);
    for (int v = 1; v <= n + 1; ++v) lf_[v] = lf_[v - 1] + std::log((double)v);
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
    layer_classes_[0][root].push_back({0.0, 0.0});
    double p = 0.0;
    std::vector<int> y(m_), child(m_);

    for (int col = 0; col < c_ - 1; ++col) {
      // States of the next layer are created while this one is
      // processed; this layer is fixed once we start it.
      for (size_t id = 0; id < layer_state_[col].size(); ++id) {
        std::vector<Class>& cl = layer_classes_[col][id];
        if (cl.empty()) continue;
        c_reached[col] += 1;
        c_cls_pre[col] += cl.size();
        merge_classes(cl);
        c_cls_post[col] += cl.size();
        std::vector<double> cum(cl.size() + 1, -INFINITY);
        for (size_t k = 0; k < cl.size(); ++k)
          cum[k + 1] = log_add(cum[k], cl[k].log_count + cl[k].q);
        const std::vector<int> state = layer_state_[col][id];
        n_reached_ += 1;
        for_each_fill(state, cols_[col], y,
            [&](double w, double log_mult) {
          c_fills[col] += 1;
          for (int r = 0; r < m_; ++r) child[r] = state[r] - y[r];
          std::sort(child.begin(), child.end());
          const int cid = state_id(col + 1, child);
          classify(col + 1, cid, child, cl, cum, w, log_mult, p);
        });
        std::vector<Class>().swap(cl);
      }
    }
    return std::min(p, 1.0);
  }

  // Per-layer counters, indexed by the layer of the child (ccol) or
  // of the state being processed (col).
  bool oracle_ = false;
  std::vector<double> c_built, c_reached, c_cls_pre, c_cls_post,
      c_fills, c_add, c_drop, c_carry, c_carry_xhi, c_carry_xlo,
      c_carry_xboth, c_trans_carry, c_trans_carry_xboth;

  void init_counters() {
    for (auto* v : {&c_built, &c_reached, &c_cls_pre, &c_cls_post,
                    &c_fills, &c_add, &c_drop, &c_carry, &c_carry_xhi,
                    &c_carry_xlo, &c_carry_xboth, &c_trans_carry,
                    &c_trans_carry_xboth})
      v->assign(c_, 0.0);
  }

  double n_states() const {
    double s = 0;
    for (const auto& l : layer_state_) s += l.size();
    return s;
  }
  double n_reached() const { return n_reached_; }
  double n_exact() const { return n_exact_; }

 private:
  std::vector<int> rows_, cols_;
  int m_, c_, bits_;
  bool exact_fallback_;
  std::vector<double> lf_;
  double log_k_, room_;
  // Per layer (next column to fill): key -> id, state, future bounds,
  // and the classes carried into the state.
  std::vector<std::unordered_map<uint64_t, int>> layer_key_;
  std::vector<std::vector<std::vector<int>>> layer_state_;
  std::vector<std::vector<Future>> layer_future_;
  std::vector<std::vector<std::vector<Class>>> layer_classes_;
  std::vector<std::unordered_map<uint64_t, std::pair<double, double>>>
      exact_memo_;
  double n_reached_ = 0, n_exact_ = 0;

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
    c_built[col] += 1;
    layer_state_[col].push_back(state);
    layer_future_[col].push_back(future_bounds(col, state));
    layer_classes_[col].emplace_back();
    return id;
  }

  // Splits the classes at one transition into S (added), outside S
  // (dropped) and undecided (carried), using the child's bounds;
  // with exact_fallback, undecided classes trigger exact extremes.
  void classify(int ccol, int cid, const std::vector<int>& child,
                const std::vector<Class>& cl, const std::vector<double>& cum,
                double w, double log_mult, double& p) {
    Future& f = layer_future_[ccol][cid];
    size_t s_end = upper_q(cl, room_ - w - f.hi);
    size_t u_beg = upper_q(cl, room_ - w - f.lo);
    if (s_end < u_beg && exact_fallback_ && !f.exact) {
      const std::pair<double, double> e = exact_extremes(ccol, child);
      f.hi = e.first;
      f.lo = e.second;
      f.exact = true;
      s_end = upper_q(cl, room_ - w - f.hi);
      u_beg = upper_q(cl, room_ - w - f.lo);
    }
    c_add[ccol] += s_end;
    c_drop[ccol] += cl.size() - u_beg;
    if (u_beg > s_end) {
      c_carry[ccol] += u_beg - s_end;
      c_trans_carry[ccol] += 1;
      if (oracle_) {
        // Run with exact_fallback off, so the memo serves only the
        // oracle; its calls are kept out of n_exact.
        const double ne = n_exact_;
        const std::pair<double, double> e = exact_extremes(ccol, child);
        n_exact_ = ne;
        const size_t se_x = upper_q(cl, room_ - w - e.first);
        const size_t ub_x = upper_q(cl, room_ - w - e.second);
        c_carry_xhi[ccol] += u_beg - se_x;
        c_carry_xlo[ccol] += ub_x - s_end;
        c_carry_xboth[ccol] += ub_x - se_x;
        if (ub_x > se_x) c_trans_carry_xboth[ccol] += 1;
      }
    }
    if (s_end > 0)
      p += std::exp(cum[s_end] + log_k_ + w + log_mult + f.mass);
    std::vector<Class>& dst = layer_classes_[ccol][cid];
    for (size_t k = s_end; k < u_beg; ++k)
      dst.push_back({cl[k].q + w, cl[k].log_count + log_mult});
  }

  Future future_bounds(int col, const std::vector<int>& r) const {
    Future f;
    int total = 0;
    double mass = 0.0;
    for (int v : r) { total += v; mass -= lf_[v]; }
    for (int j = col; j < c_; ++j) mass -= lf_[cols_[j]];
    f.mass = mass + lf_[total];
    const int k = c_ - col;   // remaining columns
    if (k == 1) {
      double v = 0.0;
      for (int x : r) v -= lf_[x];
      f.hi = f.lo = v;
      f.exact = true;
      return f;
    }
    // Upper bound (a): capped water-filling per column.
    double up_a = 0.0;
    for (int j = col; j < c_; ++j) up_a += water_fill(cols_[j], r);
    // Upper bound (b): even split per row over k columns.
    double up_b = 0.0;
    for (int x : r) up_b += even_split(x, k);
    f.hi = std::min(up_a, up_b);
    if (k == 2) f.hi = two_column_max(r, cols_[col]);
    // Lower bounds: concentration per column and per row.
    std::vector<int> rem_cols(cols_.begin() + col, cols_.end());
    double lo_a = 0.0, lo_b = 0.0;
    for (int j = col; j < c_; ++j) lo_a -= concentrate(cols_[j], r);
    for (int x : r) lo_b -= concentrate(x, rem_cols);
    f.lo = std::max(lo_a, lo_b);
    f.exact = false;
    return f;
  }

  // max of -sum log(y_t!) with sum y_t = total, 0 <= y_t <= caps_t
  // (caps sorted ascending): saturate small caps, split the rest
  // evenly.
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

  // max of sum log(y_t!) with sum y_t = total, 0 <= y_t <= caps_t:
  // fill the largest caps first.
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

  // Exact max of sum_i [-log(y_i!) - log((r_i - y_i)!)] with
  // sum y_i = a: separable and concave, so greedy over increments.
  double two_column_max(const std::vector<int>& r, int a) const {
    double v = 0.0;
    for (int x : r) v -= lf_[x];
    std::vector<int> t(m_, 0);
    for (int step = 0; step < a; ++step) {
      int best = -1;
      double best_inc = -INFINITY;
      for (int i = 0; i < m_; ++i) {
        if (t[i] >= r[i]) continue;
        const double inc = std::log((double)(r[i] - t[i])) -
                           std::log((double)(t[i] + 1));
        if (inc > best_inc) { best_inc = inc; best = i; }
      }
      v += best_inc;
      ++t[best];
    }
    return v;
  }

  // Exact extremes by memoized backward induction (version 1).
  std::pair<double, double> exact_extremes(int col,
                                           const std::vector<int>& state) {
    if (col == c_ - 1) {
      double v = 0.0;
      for (int x : state) v -= lf_[x];
      return {v, v};
    }
    const uint64_t k = key(state);
    auto it = exact_memo_[col].find(k);
    if (it != exact_memo_[col].end()) return it->second;
    n_exact_ += 1;
    double hi = -INFINITY, lo = INFINITY;
    std::vector<int> y(m_), child(m_);
    for_each_fill(state, cols_[col], y, [&](double w, double) {
      for (int r = 0; r < m_; ++r) child[r] = state[r] - y[r];
      std::sort(child.begin(), child.end());
      const std::pair<double, double> e = exact_extremes(col + 1, child);
      hi = std::max(hi, w + e.first);
      lo = std::min(lo, w + e.second);
    });
    exact_memo_[col][k] = {hi, lo};
    return {hi, lo};
  }

  // Calls f(w, log_mult) for every fill y of one column, up to
  // symmetry among rows with equal residual totals.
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
      if (left == 0) f(w, log_multiplicity(state, y));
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

  double log_multiplicity(const std::vector<int>& state,
                          const std::vector<int>& y) const {
    double v = 0.0;
    int g = 1, run = 1;
    for (int i = 1; i <= m_; ++i) {
      const bool same_group = i < m_ && state[i] == state[i - 1];
      if (same_group && y[i] == y[i - 1]) ++run;
      else { v -= lf_[run]; run = 1; }
      if (same_group) ++g;
      else { v += lf_[g]; g = 1; }
    }
    return v;
  }

  static size_t upper_q(const std::vector<Class>& cl, double cut) {
    return std::upper_bound(cl.begin(), cl.end(), cut,
        [](double v, const Class& k) { return v < k.q; }) - cl.begin();
  }

  static void merge_classes(std::vector<Class>& v) {
    std::sort(v.begin(), v.end(),
              [](const Class& a, const Class& b) { return a.q < b.q; });
    size_t out = 0;
    for (size_t i = 0; i < v.size(); ++i) {
      if (out > 0 && v[i].q - v[out - 1].q < MERGE_TOL)
        v[out - 1].log_count = log_add(v[out - 1].log_count, v[i].log_count);
      else
        v[out++] = v[i];
    }
    v.resize(out);
  }
};

}  // namespace

// [[Rcpp::export(name = "v4_count")]]
List v4_count(IntegerMatrix dat, bool oracle = false) {
  const bool exact_fallback = false;
  std::vector<int> rows, cols, keep_r, keep_c;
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
  if (rows.size() < 2 || cols.size() < 2) return List::create();

  int n = 0;
  for (int v : rows) n += v;
  double log_p_obs = -std::lgamma(n + 1.0);
  for (int v : rows) log_p_obs += std::lgamma(v + 1.0);
  for (int v : cols) log_p_obs += std::lgamma(v + 1.0);
  for (int i : keep_r)
    for (int j : keep_c) log_p_obs -= std::lgamma(dat(i, j) + 1.0);

  if (rows.size() > cols.size()) std::swap(rows, cols);
  std::sort(cols.begin(), cols.end());

  BoundNetwork net(rows, cols, log_p_obs, exact_fallback);
  net.init_counters();
  net.oracle_ = oracle;
  const double p = net.p_value();
  DataFrame layers = DataFrame::create(
      Named("layer") = seq_len(cols.size()) - 1,
      Named("built") = net.c_built, Named("reached") = net.c_reached,
      Named("cls_pre") = net.c_cls_pre, Named("cls_post") = net.c_cls_post,
      Named("fills") = net.c_fills, Named("add") = net.c_add,
      Named("drop") = net.c_drop, Named("carry") = net.c_carry,
      Named("carry_xhi") = net.c_carry_xhi,
      Named("carry_xlo") = net.c_carry_xlo,
      Named("carry_xboth") = net.c_carry_xboth,
      Named("trans_carry") = net.c_trans_carry,
      Named("trans_carry_xboth") = net.c_trans_carry_xboth);
  return List::create(Named("p") = p, Named("m") = (int)rows.size(),
                      Named("c") = (int)cols.size(),
                      Named("layers") = layers);
}

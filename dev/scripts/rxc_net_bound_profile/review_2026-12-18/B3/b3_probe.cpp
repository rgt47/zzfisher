// nettree_switch.cpp: src/rxc_net_bound2.cpp (NetTree) with two
// switches, for timing the tree steps alone. settle = false skips the
// group settlement of column fills (both tests in fill()); finish =
// false makes the last two columns go through the ordinary network
// steps instead of the two-column finish. With both true the code
// path is NetTree's. Everything else is unchanged.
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
//   4. States are stored flat, one array per layer, and the class
//      list of a state is the only per-state allocation. The last
//      layer stores no states at all (see 6).
//   5. State keys are found in a flat open-addressing table instead
//      of std::unordered_map.
//   6. The last two columns are finished as in the last-column solver
//      of the tree routine (rxc_tree_dp.cpp): a backward pass over
//      the residual rows gives the exact largest and smallest
//      completion for every (row, budget), and a depth-first search
//      over the second-to-last column stops where no class of the
//      state is undecided, adding the counted classes times the
//      subtree's closed-form mass (Vandermonde's convolution).
//
// A second study (docs/rxc_net_bound_speedup_study_2026-11-24.md)
// added, again without changing any p-value:
//
//   7. Column fills are settled in groups. While a fill is built row
//      by row, the even split of each remaining row over the
//      remaining columns bounds every completion; when even the
//      largest class of the state stays in S, the whole subtree is
//      added in closed form and its child states are never built. The
//      same test is made once more at the complete fill.
//   8. The exact two-column bound starts from the proportional
//      allocation and exchanges single units while that gains.
//   9. The two-column search handles its last two rows in a loop.
//  10. Per-row scratch arrays have fixed size, only two layers exist
//      and are reused, and the observed table's weight is read from
//      the kernel's own table of log factorials.
//  11. A run of carried classes that is short relative to the state's
//      list is inserted class by class instead of rewriting the list.
//
// A C++ review (docs/rxc_net_bound2_cpp_review_2026-11-24.md) then
// made the integer arithmetic safe for large totals and on platforms
// where long has 32 bits, built the table of log factorials with a
// compensated sum, made the exchange test of the two-column bound an
// exact integer comparison, added an interrupt check, and replaced
// the binary search by a branch-free one. A second interrupt check,
// inside fill(), was added on 2026-11-25: on a 5 x 4 table with
// total 1,659 the enumeration of one column's fills ran for over an
// hour without reaching the check between states.
//
// The exact fallback of version 4 is dropped: the profile found that
// exact extremes change the classes carried by under 1% on the
// classical problems.

#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>
#include <unordered_set>
#include <string>

using namespace Rcpp;

namespace {

const double TIE_TOL = 3.45254e-7;
const double MERGE_TOL = 1e-10;
// State keys pack the rows into 64 bits, and the per-row scratch
// arrays have this size.
const int MAX_ROWS = 64;

// q: accumulated log-weight of the partial tables in the class;
// count: their number, on a linear scale.
struct Class { double q; double count; };

struct Future {
  double hi, lo;   // bounds on the future log-weight
  double mass;     // log of the closed-form future mass
};

double log_add(double a, double b) {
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

  void reset() {
    std::fill(ids.begin(), ids.end(), -1);
    n = 0;
  }

  void grow() {
    std::vector<uint64_t> old_keys(std::max<size_t>(64, 2 * ids.size()), 0);
    std::vector<int> old_ids(old_keys.size(), -1);
    old_keys.swap(keys);
    old_ids.swap(ids);
    n = 0;
    for (size_t i = 0; i < old_ids.size(); ++i)
      if (old_ids[i] >= 0) find_or_add(old_keys[i], old_ids[i]);
  }
};

// The states of one layer (one per set of sorted residual row
// totals): key -> id, the residual totals (m ints each), the bound on
// each state's future, and the classes carried into it. Only two
// layers are alive at a time, and reset() keeps their buffers.
struct Layer {
  KeyTable key;
  std::vector<int> state;
  std::vector<Future> future;
  std::vector<std::vector<Class>> classes;
  size_t n = 0;   // states in use; classes[n..] are spare buffers

  void reset() {
    key.reset();
    state.clear();
    future.clear();
    n = 0;
  }
};

class BoundNetwork2 {
 public:
  BoundNetwork2(const std::vector<int>& rows, const std::vector<int>& cols,
                const IntegerMatrix& dat, bool settle, bool finish, int drop, int frev)
      : settle_(settle), finish_(finish), drop_(drop), frev_(frev), built_(cols.size(), 0), reached_(cols.size(), 0),
        classes_(cols.size(), 0), carried_(cols.size(), 0),
        rows_(rows), cols_(cols), m_((int)rows.size()),
        c_((int)cols.size()) {
    // the fixed per-row arrays and the 64-bit state key both need this
    bits_ = 1;
    while ((int64_t{1} << bits_) <= rows_.back()) ++bits_;
    if (m_ > MAX_ROWS || bits_ * m_ > 64)
      Rcpp::stop("table too large for 64-bit state keys");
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
    fact_[0] = 1.0;
    for (int v = 1; v <= m_; ++v) fact_[v] = fact_[v - 1] * v;
    log_k_ = -lf_[n];
    for (int v : rows_) log_k_ += lf_[v];
    for (int v : cols_) log_k_ += lf_[v];
    // log P(observed) - log_k_ = -sum log(cell!)
    room_ = std::log1p(TIE_TOL);
    for (int v : dat) room_ -= lf_[v];
    csort_.resize(c_);
    for (int j = 0; j < c_; ++j) { csort_[j].assign(cols_.begin() + j, cols_.end()); std::sort(csort_[j].begin(), csort_[j].end()); }
    leafL.assign(c_, 0); sleafL.assign(c_, 0); sgroupL.assign(c_, 0); dleafL.assign(c_, 0); dgroupL.assign(c_, 0); nodesL.assign(c_, 0); nocarryL.assign(c_, 0); transL.assign(c_, 0);
  }

  double p_value() {
    Layer cur, next;
    const int root = state_id(cur, 0, rows_.data());   // rows_ is ascending
    cur.classes[root].push_back({0.0, 1.0});
    const int last = c_ - 1;

    for (int col = 0; col < last; ++col) {
      for (size_t id = 0; id < cur.n; ++id) {
        std::vector<Class>& cl = cur.classes[id];
        if (cl.empty()) continue;
        if ((++ticks_ & 1023) == 0) Rcpp::checkUserInterrupt();
        reached_[col] += 1;
        classes_[col] += cl.size();
        cum_.assign(cl.size() + 1, -INFINITY);
        for (size_t k = 0; k < cl.size(); ++k) {
          if (!std::isfinite(cl[k].count))
            Rcpp::stop("class count overflow");
          cum_[k + 1] =
              log_add(cum_[k], std::log(cl[k].count) + cl[k].q + log_k_);
        }
        // cur is not resized while it is processed: new states go to
        // next.
        const int* state = &cur.state[id * m_];
        if (finish_ && col + 1 == last) {
          two_column_finish(state, cols_[col], cl);
          continue;
        }
        for_each_fill(state, col, cl, [&](double w, double mult) {
          for (int r = 0; r < m_; ++r) child_[r] = state[r] - y_[r];
          // Finish off: the last column is forced, so its future is
          // exact and every class is added or dropped on arrival, with
          // no state stored (as in rxc_net_bound_lean.cpp).
          if (col + 1 == last) {
            double v = 0.0;
            for (int r = 0; r < m_; ++r) v -= lf_[child_[r]];
            const Future fx = {v, v, v};
            classify(col + 1, fx, sink_, cl, w, mult);
            return;
          }
          std::sort(child_, child_ + m_);
          const int cid = state_id(next, col + 1, child_);
          classify(col + 1, next.future[cid], next.classes[cid], cl, w, mult);
        });
      }
      cur.reset();
      std::swap(cur, next);
    }
    // With the finish off, the last layer's bounds are exact (hi ==
    // lo), so no class should be carried into it; one that were would
    // be lost.
    if (!finish_ && (carried_[last] > 0 || !sink_.empty()))
      Rcpp::stop("classes carried into the last layer");
    return std::min(p_, 1.0);
  }

  const bool settle_, finish_;
  const int drop_, frev_;
  double tiedv = 0; double v3 = 0, u3 = 0, c3 = 0, b3 = 0, d3 = 0; bool in3_ = false; std::vector<char> seen3_;
  std::vector<std::vector<int>> csort_;
  std::vector<double> leafL, sleafL, sgroupL, dleafL, dgroupL, nodesL, nocarryL, transL;
  std::vector<double> lc_; int lc_col_ = -1; double sufdn_[MAX_ROWS + 1]; int cur_col_ = 0;
  // Phase A counters (nettree_count.cpp only).
  double n_trans = 0, n_all_add = 0, n_all_drop = 0, n_mixed = 0;
  double cls_add = 0, cls_drop = 0, cls_carry = 0;
  double n_leaf = 0, n_settle_leaf = 0, n_settle_group = 0;
  double n_finish = 0, n_cells = 0, n_dfs = 0, n_dfs_add = 0,
         n_dfs_drop = 0, n_dfs_leafrows = 0;
  std::unordered_set<std::string> cell_keys;
  // Per layer: states built and reached, classes after merging, and
  // classes carried into the layer.
  std::vector<double> built_, reached_, classes_, carried_;

 private:
  const std::vector<int>& rows_;   // ascending
  const std::vector<int>& cols_;   // ascending
  int m_, c_, bits_;
  std::vector<double> lf_, lg_;   // log v!, log v
  double fact_[MAX_ROWS + 1];     // v!
  double log_k_, room_, p_ = 0.0;
  // Scratch, reused across states and fills.
  int y_[MAX_ROWS], child_[MAX_ROWS], suffix_[MAX_ROWS + 1];
  std::vector<double> cum_;
  std::vector<double> es_;        // even split of v over the later columns
  int es_col_ = -1;
  double sufup_[MAX_ROWS + 1], tail_mass_ = 0.0;
  struct Cell { double hi, lo, lmass; };
  std::vector<Cell> cell_;        // two_column_finish
  double sumlf_[MAX_ROWS + 1];
  int width_ = 0;
  unsigned ticks_ = 0;   // states processed, for the interrupt check
  unsigned fill_ticks_ = 0;   // calls of fill(), likewise
  std::vector<Class> buf_;
  std::vector<Class> sink_;   // must stay empty: see the finish-off path

  uint64_t key(const int* s) const {
    uint64_t k = 0;
    for (int i = 0; i < m_; ++i) k = (k << bits_) | (uint64_t)s[i];
    return k;
  }

  int state_id(Layer& layer, int col, const int* state) {
    const int id = layer.key.find_or_add(key(state), (int)layer.n);
    if (id < (int)layer.n) return id;
    layer.state.insert(layer.state.end(), state, state + m_);
    layer.future.push_back(future_bounds(col, state));
    if (layer.classes.size() == layer.n) layer.classes.emplace_back();
    else layer.classes[layer.n].clear();
    ++layer.n;
    built_[col] += 1;
    return id;
  }

  // Splits the classes at one transition into S (added), outside S
  // (dropped) and undecided (carried into dst), using the child's
  // future f.
  void classify(int ccol, const Future& f, std::vector<Class>& dst,
                const std::vector<Class>& cl, double w, double mult) {
    const size_t s_end = upper_q(cl, room_ - w - f.hi);
    const size_t u_beg = upper_q(cl, room_ - w - f.lo);
    n_trans += 1; transL[ccol - 1] += 1; if (s_end == u_beg) nocarryL[ccol - 1] += 1;
    if (s_end == cl.size()) n_all_add += 1;
    else if (u_beg == 0) n_all_drop += 1;
    else n_mixed += 1;
    cls_add += s_end; cls_carry += u_beg - s_end; cls_drop += cl.size() - u_beg;
    if (s_end > 0) p_ += mult * std::exp(cum_[s_end] + w + f.mass);
    if (u_beg > s_end) {
      merge_run(dst, cl, s_end, u_beg, w, mult);
      carried_[ccol] += u_beg - s_end;
    }
  }

  // Bounds on the future of a state r (ascending) with columns col..
  // left; see rxc_net_bound.cpp for their derivation.
  Future future_bounds(int col, const int* r) const {
    Future f;
    int total = 0;
    double mass = 0.0;
    for (int i = 0; i < m_; ++i) { total += r[i]; mass -= lf_[r[i]]; }
    for (int j = col; j < c_; ++j) mass -= lf_[cols_[j]];
    f.mass = mass + lf_[total];
    const int k = c_ - col;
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
      lo_b -= concentrate(r[i], csort_[col].data(), k);
    f.lo = std::max(lo_a, lo_b);
    return f;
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

  // Exact max of sum_i [-log(y_i!) - log((r_i - y_i)!)] with
  // sum y_i = a. The objective is separable and concave: start from
  // the proportional allocation, add the remaining units greedily,
  // then move single units between rows while that gains.
  double two_column_max(const int* r, int a) const {
    int y[MAX_ROWS];
    int64_t total = 0;
    for (int i = 0; i < m_; ++i) total += r[i];
    int rem = a;
    for (int i = 0; i < m_; ++i) {
      y[i] = (int)((int64_t)a * r[i] / total);
      rem -= y[i];
    }
    // gain of one more unit in row i, and of one unit fewer in row j
    const auto up = [&](int i) {
      return y[i] < r[i] ? lg_[r[i] - y[i]] - lg_[y[i] + 1] : -INFINITY;
    };
    const auto down = [&](int j) {
      return y[j] > 0 ? lg_[y[j]] - lg_[r[j] - y[j] + 1] : -INFINITY;
    };
    for (;;) {
      int bi = 0, bj = 0;
      for (int i = 1; i < m_; ++i) {
        if (up(i) > up(bi)) bi = i;
        if (down(i) > down(bj)) bj = i;
      }
      if (rem > 0) { ++y[bi]; --rem; continue; }
      // exact test of up(bi) + down(bj) > 0
      if (bi == bj || (int64_t)(r[bi] - y[bi]) * y[bj] <=
                          (int64_t)(y[bi] + 1) * (r[bj] - y[bj] + 1))
        break;
      ++y[bi];
      --y[bj];
    }
    double v = 0.0;
    for (int i = 0; i < m_; ++i) v -= lf_[y[i]] + lf_[r[i] - y[i]];
    return v;
  }

  // Calls f(w, mult, log_mult) for every fill y_ of column col, up to
  // symmetry among rows with equal residual totals; mult is the
  // number of fills the representative y_ stands for. Fills are built
  // row by row, and a partial fill whose every completion puts every
  // class of cl in S is settled at once (see fill).
  template <class F>
  void for_each_fill(const int* state, int col, const std::vector<Class>& cl,
                     F f) {
    const int k = c_ - col;   // columns left, this one included
    if (es_col_ != col) {
      es_.resize(rows_.back() + 1);
      for (size_t v = 0; v < es_.size(); ++v) es_[v] = even_split((int)v, k - 1);
      es_col_ = col;
    }
    suffix_[m_] = 0;
    sumlf_[m_] = sufup_[m_] = 0.0;
    for (int i = m_ - 1; i >= 0; --i) {
      suffix_[i] = suffix_[i + 1] + state[i];
      sumlf_[i] = sumlf_[i + 1] + lf_[state[i]];
      sufup_[i] = sufup_[i + 1] + even_split(state[i], k);
    }
    tail_mass_ = lf_[suffix_[0] - cols_[col]];
    for (int j = col + 1; j < c_; ++j) tail_mass_ -= lf_[cols_[j]];
    cur_col_ = col;
    if (drop_) {
      if (lc_col_ != col) { lc_.resize(rows_.back() + 1); for (size_t v = 0; v < lc_.size(); ++v) lc_[v] = concentrate((int)v, csort_[col + 1].data(), k - 1); lc_col_ = col; }
      sufdn_[m_] = 0.0;
      for (int i = m_ - 1; i >= 0; --i) sufdn_[i] = sufdn_[i + 1] + concentrate(state[i], csort_[col].data(), k);
    }
    fill(0, cols_[col], 0.0, 0.0, 0.0, 0.0, state, cl, f);
  }

  // Rows 0..i-1 of the column are placed (weight w); up bounds the
  // log-weight their residuals can still reach in the later columns
  // (even split), and lfs is sum log (residual!). At the start of a
  // group of tied rows, the even-split bound on rows i.. over all
  // remaining columns bounds every completion. If the largest class
  // is in S even then, all classes are, for every completion, and the
  // mass of the completions has a closed form: Vandermonde's
  // convolution over the rest of the column times the mass of all
  // tables on the later columns.
  template <class F>
  void fill(int i, int left, double w, double up, double lfs, double dn,
            const int* state, const std::vector<Class>& cl, F& f) {
    // One column can have tens of millions of fills on a table with
    // large totals, so the check between states is not enough.
    if ((++fill_ticks_ & 0xFFFF) == 0) Rcpp::checkUserInterrupt();
    nodesL[cur_col_] += 1;
    if (i == m_) {
      if (left == 0) {
        leafL[cur_col_] += 1;
        if (drop_ && cl.front().q > room_ - (w - dn)) { dleafL[cur_col_] += 1; return; }
        const double mult = multiplicity(state, m_);
        n_leaf += 1;
        if (settle_ && cl.back().q <= room_ - (w + up)) {
          n_settle_leaf += 1; sleafL[cur_col_] += 1;
          p_ += mult * std::exp(cum_.back() + w + tail_mass_ - lfs);
        } else
          f(w, mult);
      }
      return;
    }
    if (settle_ && i > 0 && state[i] != state[i - 1] &&
        cl.back().q <= room_ - (w + up + sufup_[i])) {
      n_settle_group += 1; sgroupL[cur_col_] += 1;
      p_ += multiplicity(state, i) *
            std::exp(cum_.back() + w + tail_mass_ - lfs + lf_[suffix_[i]] -
                     lf_[left] - lf_[suffix_[i] - left] - sumlf_[i]);
      return;
    }
    if (drop_ && cl.front().q > room_ - (w - dn - sufdn_[i])) { dgroupL[cur_col_] += 1; return; }
    const int lo = std::max(0, left - suffix_[i + 1]);
    int hi = std::min(state[i], left);
    if (i > 0 && state[i] == state[i - 1]) hi = std::min(hi, y_[i - 1]);
    for (int v = lo; v <= hi; ++v) {
      y_[i] = v;
      fill(i + 1, left - v, w - lf_[v], up + es_[state[i] - v],
           lfs + lf_[state[i] - v], drop_ ? dn + lc_[state[i] - v] : 0.0, state, cl, f);
    }
  }

  // For the first len rows: per group of rows with equal residual
  // totals, g! / prod(run!), where the runs are the rows of the group
  // with equal y. len must end a group.
  double multiplicity(const int* state, int len) const {
    double num = 1.0, den = 1.0;
    int g = 1, run = 1;
    for (int i = 1; i <= len; ++i) {
      const bool same_group = i < len && state[i] == state[i - 1];
      if (same_group && y_[i] == y_[i - 1]) ++run;
      else { den *= fact_[run]; run = 1; }
      if (same_group) ++g;
      else { num *= fact_[g]; g = 1; }
    }
    return num / den;   // an integer, exact while num < 2^53
  }

  // Last two columns of a state r with a units in the first of them.
  // cell_[k * w + b] holds, for rows k.. sharing b units: hi and lo,
  // the exact max and min of sum_i h_i(y_i) with
  // h_i(y) = -log y! - log (r_i - y)! and sum_i y_i = b; and lmass,
  // the log of the sum over those completions of exp(sum_i h_i(y_i)),
  // which is log C(R_k, b) - sum_{i >= k} log r_i!.
  void two_column_finish(const int* r, int a, const std::vector<Class>& cl) {
    int rr[MAX_ROWS];
    if (frev_) { for (int i = 0; i < m_; ++i) rr[i] = r[m_ - 1 - i]; r = rr; }
    const int w = a + 1;
    width_ = w;
    suffix_[m_] = 0;
    sumlf_[m_] = 0.0;
    for (int i = m_ - 1; i >= 0; --i) {
      suffix_[i] = suffix_[i + 1] + r[i];
      sumlf_[i] = sumlf_[i + 1] + lf_[r[i]];
    }
    n_finish += 1;
    cell_.assign((m_ + 1) * w, {-INFINITY, INFINITY, -INFINITY});
    cell_[m_ * w] = {0.0, 0.0, 0.0};
    for (int k = m_ - 1; k >= 0; --k) {
      const int bmax = std::min(a, suffix_[k]);
      for (int b = std::max(0, a - (suffix_[0] - suffix_[k])); b <= bmax;
           ++b) {
        n_cells += 1;
        {
          std::string key(reinterpret_cast<const char*>(r + k),
                          sizeof(int) * (m_ - k));
          key.append(reinterpret_cast<const char*>(&b), sizeof(int));
          cell_keys.insert(key);
        }
        double vh = -INFINITY, vl = INFINITY;
        const int ylo = std::max(0, b - suffix_[k + 1]);
        const int yhi = std::min(r[k], b);
        for (int y = ylo; y <= yhi; ++y) {
          const double h = -lf_[y] - lf_[r[k] - y];
          vh = std::max(vh, h + cell_[(k + 1) * w + b - y].hi);
          vl = std::min(vl, h + cell_[(k + 1) * w + b - y].lo);
        }
        cell_[k * w + b] = {vh, vl, lf_[suffix_[k]] - lf_[b] -
                            lf_[suffix_[k] - b] - sumlf_[k]};
      }
    }
    seen3_.assign(w, 0);
    const double before = n_dfs + n_dfs_leafrows;
    finish_dfs(r, 0, a, 0.0, cl);
    bool tied = false; for (int i = 0; i + 1 < m_; ++i) if (r[i] > 0 && r[i] == r[i + 1]) tied = true;
    if (tied) tiedv += n_dfs + n_dfs_leafrows - before;
  }

  void finish_dfs(const int* r, int k, int b, double past,
                  const std::vector<Class>& cl) {
    const int w = width_;
    const Cell& here = cell_[k * w + b];
    const size_t s = upper_q(cl, room_ - past - here.hi);
    const size_t u = upper_q(cl, room_ - past - here.lo);
    n_dfs += 1; if (in3_) c3 += 1;
    if (s == u) {
      if (s == cl.size()) n_dfs_add += 1;
      else if (s == 0) n_dfs_drop += 1;
      if (s > 0) p_ += std::exp(cum_[s] + past + here.lmass);
      return;
    }
    const int ylo = std::max(0, b - suffix_[k + 1]);
    const int yhi = std::min(r[k], b);
    if (k == m_ - 2) {
      n_dfs_leafrows += yhi - ylo + 1; if (in3_) c3 += yhi - ylo + 1;
      for (int y = ylo; y <= yhi; ++y) {
        const double v = past - lf_[y] - lf_[r[k] - y] - lf_[b - y] -
                         lf_[r[k + 1] - (b - y)];
        const size_t t = upper_q(cl, room_ - v);
        if (t > 0) p_ += std::exp(cum_[t] + v);
      }
      return;
    }
    const bool top3 = (k == m_ - 3);
    if (top3) { v3 += 1; u3 += (double)(u - s); in3_ = true;
      if (!seen3_[b]) { seen3_[b] = 1; d3 += 1; for (int y = ylo; y <= yhi; ++y) { const int bb = b - y; b3 += std::min(r[k + 1], bb) - std::max(0, bb - suffix_[k + 2]) + 1; } } }
    for (int y = ylo; y <= yhi; ++y)
      finish_dfs(r, k + 1, b - y, past - lf_[y] - lf_[r[k] - y], cl);
    if (top3) in3_ = false;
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
    if (4 * (e - b) < v.size()) {
      for (; b < e; ++b) {
        const Class x = {cl[b].q + w, cl[b].count * mult};
        const size_t pos = upper_q(v, x.q);
        if (pos > 0 && x.q - v[pos - 1].q < MERGE_TOL) {
          v[pos - 1].count += x.count;
        } else if (pos < v.size() && v[pos].q - x.q < MERGE_TOL) {
          v[pos].q = x.q;
          v[pos].count += x.count;
        } else {
          v.insert(v.begin() + pos, x);
        }
      }
      return;
    }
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

// Nonzero margins of dat, the shorter set as rows, both ascending;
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
  std::sort(rows.begin(), rows.end());
  std::sort(cols.begin(), cols.end());
  return true;
}

}  // namespace

// With stats = TRUE, returns a list: the p-value and, per layer, the
// states built and reached, classes after merging and classes
// carried in (the last layer stores no states, so its counts are 0).
// [[Rcpp::export(rng = false)]]
List b3_probe(IntegerMatrix dat, bool settle = true,
                   bool finish = true, int drop = 0, int frev = 0, IntegerVector perm = IntegerVector(0), bool tswap = false) {
  std::vector<int> rows, cols;
  if (!margins(dat, rows, cols)) return List::create(_["p"] = 1.0);
  if (tswap) std::swap(rows, cols);
  if (perm.size() == (int)cols.size()) { std::vector<int> c2(cols.size()); for (size_t j = 0; j < cols.size(); ++j) c2[j] = cols[perm[j]]; cols = c2; }
  BoundNetwork2 net(rows, cols, dat, settle, finish, drop, frev);
  const double p = net.p_value();
  double built = 0;
  for (double v : net.built_) built += v;
  return List::create(_["p"] = p, _["built"] = built,
    _["trans"] = net.n_trans, _["all_add"] = net.n_all_add,
    _["all_drop"] = net.n_all_drop, _["mixed"] = net.n_mixed,
    _["cls_add"] = net.cls_add, _["cls_drop"] = net.cls_drop,
    _["cls_carry"] = net.cls_carry, _["leaf"] = net.n_leaf,
    _["settle_leaf"] = net.n_settle_leaf,
    _["settle_group"] = net.n_settle_group, _["finish"] = net.n_finish,
    _["cells"] = net.n_cells,
    _["cells_distinct"] = (double)net.cell_keys.size(),
    _["dfs"] = net.n_dfs, _["dfs_add"] = net.n_dfs_add,
    _["dfs_drop"] = net.n_dfs_drop, _["dfs_leafrows"] = net.n_dfs_leafrows,
    _["layers"] = DataFrame::create(_["built"] = net.built_, _["reached"] = net.reached_, _["classes"] = net.classes_, _["carried"] = net.carried_,
      _["nodes"] = net.nodesL, _["tiedv"] = net.tiedv, _["v3"] = net.v3, _["u3"] = net.u3, _["c3"] = net.c3, _["b3"] = net.b3, _["d3"] = net.d3, _["leaf"] = net.leafL, _["sleaf"] = net.sleafL, _["sgroup"] = net.sgroupL, _["dleaf"] = net.dleafL, _["dgroup"] = net.dgroupL, _["trans"] = net.transL, _["nocarry"] = net.nocarryL));
}


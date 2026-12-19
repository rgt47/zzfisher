// v5r_exch.cpp (C++ review; parent v5r_fixes.cpp). Two changes on
// v5r_fixes. (1) The exchange loop of two_column_max decides whether
// moving one unit from row j to row i gains by an exact integer
// comparison, (r_i - y_i) y_j > (y_i + 1)(r_j - y_j + 1), instead of
// comparing a sum of logarithms with 1e-12: the logarithms only pick
// the candidate pair. No rounding can stop the loop early or make it
// cycle, at any table size. (2) The carried-classes counter is updated
// only when classes are carried, so that a bound inverted by rounding
// cannot wrap the unsigned difference.

#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

using namespace Rcpp;

namespace {

const double TIE_TOL = 3.45254e-7;
const double MERGE_TOL = 1e-10;
const int MAX_ROWS = 64;   // state keys pack the rows into 64 bits

// count: number of tables (paths) in the class, on a linear scale.
struct Class { double q; double count; };

struct Future {
  double hi, lo;   // bounds on the future log-weight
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

  void reset() {
    std::fill(ids.begin(), ids.end(), -1);
    n = 0;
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
                const IntegerMatrix& dat)
      : built_(cols.size(), 0), reached_(cols.size(), 0),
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
    for (int v = 1; v <= n + 1; ++v) {
      lg_[v] = std::log((double)v);
      lf_[v] = lf_[v - 1] + lg_[v];
    }
    fact_[0] = 1.0;
    for (int v = 1; v <= m_; ++v) fact_[v] = fact_[v - 1] * v;
    log_k_ = -lf_[n];
    for (int v : rows_) log_k_ += lf_[v];
    for (int v : cols_) log_k_ += lf_[v];
    // log P(observed) - log_k_ = -sum log(cell!)
    room_ = std::log1p(TIE_TOL);
    for (int v : dat) room_ -= lf_[v];
  }

  double p_value() {
    Layer cur, next;
    const int root = state_id(cur, 0, rows_.data());   // rows_ is ascending
    cur.classes[root].push_back({0.0, 1.0});
    double p = 0.0;
    const int last = c_ - 1;

    for (int col = 0; col < last; ++col) {
      for (size_t id = 0; id < cur.n; ++id) {
        std::vector<Class>& cl = cur.classes[id];
        if (cl.empty()) continue;
        reached_[col] += 1;
        classes_[col] += cl.size();
        cum_.assign(cl.size() + 1, -INFINITY);
        for (size_t k = 0; k < cl.size(); ++k) {
          if (!std::isfinite(cl[k].count))
            Rcpp::stop("class count overflow");
          cum_[k + 1] = log_add(cum_[k], std::log(cl[k].count) + cl[k].q);
        }
        // cur is not resized while it is processed: new states go to
        // next.
        const int* state = &cur.state[id * m_];
        if (col + 1 == last) {
          two_column_finish(state, cols_[col], cl, p);
          continue;
        }
        for_each_fill(state, col, cl, p,
            [&](double w, double mult, double log_mult) {
          for (int r = 0; r < m_; ++r) child_[r] = state[r] - y_[r];
          std::sort(child_, child_ + m_);
          const int cid = state_id(next, col + 1, child_);
          classify(col + 1, next.future[cid], next.classes[cid], cl, w, mult,
                   log_mult, p);
        });
      }
      cur.reset();
      std::swap(cur, next);
    }
    return std::min(p, 1.0);
  }

  // Per layer: states built and reached, classes after merging, and
  // classes carried into the layer.
  std::vector<double> built_, reached_, classes_, carried_;

 private:
  const std::vector<int>& rows_;   // ascending
  const std::vector<int>& cols_;   // ascending
  int m_, c_, bits_;
  std::vector<double> lf_, lg_;   // log v!, log v
  double fact_[MAX_ROWS + 1];     // v!
  double log_k_, room_;
  // Scratch, reused across states and fills.
  int y_[MAX_ROWS], child_[MAX_ROWS], suffix_[MAX_ROWS + 1], step_[MAX_ROWS];
  std::vector<double> cum_;
  std::vector<double> es_;        // even split of v over the later columns
  int es_col_ = -1;
  double sufup_[MAX_ROWS + 1], tail_mass_ = 0.0;
  struct Cell { double hi, lo, lmass; };
  std::vector<Cell> cell_;        // two_column_finish
  double sumlf_[MAX_ROWS + 1];
  int width_ = 0;
  std::vector<Class> buf_;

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
                const std::vector<Class>& cl, double w, double mult,
                double log_mult, double& p) {
    const size_t s_end = upper_q(cl, room_ - w - f.hi);
    const size_t u_beg = upper_q(cl, room_ - w - f.lo);
    if (s_end > 0)
      p += std::exp(cum_[s_end] + log_k_ + w + log_mult + f.mass);
    if (u_beg > s_end) {
      merge_run(dst, cl, s_end, u_beg, w, mult);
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
      lo_b -= concentrate(r[i], &cols_[col], k);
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
  double two_column_max(const int* r, int a) {
    int* y = step_;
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
                     double& p, F f) {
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
    fill(0, cols_[col], 0.0, 0.0, 0.0, state, cl, p, f);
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
  void fill(int i, int left, double w, double up, double lfs,
            const int* state, const std::vector<Class>& cl, double& p, F& f) {
    if (i == m_) {
      if (left == 0) {
        double mult, log_mult;
        multiplicity(state, m_, mult, log_mult);
        if (cl.back().q <= room_ - (w + up))
          p += std::exp(cum_[cl.size()] + log_k_ + w + log_mult + tail_mass_ -
                        lfs);
        else
          f(w, mult, log_mult);
      }
      return;
    }
    if (i > 0 && state[i] != state[i - 1] &&
        cl.back().q <= room_ - (w + up + sufup_[i])) {
      double mult, log_mult;
      multiplicity(state, i, mult, log_mult);
      p += std::exp(cum_[cl.size()] + log_k_ + w + log_mult + tail_mass_ -
                    lfs + lf_[suffix_[i]] - lf_[left] -
                    lf_[suffix_[i] - left] - sumlf_[i]);
      return;
    }
    const int lo = std::max(0, left - suffix_[i + 1]);
    int hi = std::min(state[i], left);
    if (i > 0 && state[i] == state[i - 1]) hi = std::min(hi, y_[i - 1]);
    for (int v = lo; v <= hi; ++v) {
      y_[i] = v;
      fill(i + 1, left - v, w - lf_[v], up + es_[state[i] - v],
           lfs + lf_[state[i] - v], state, cl, p, f);
    }
    y_[i] = 0;
  }

  // For the first len rows: per group of rows with equal residual
  // totals, g! / prod(run!), where the runs are the rows of the group
  // with equal y. len must end a group.
  void multiplicity(const int* state, int len, double& mult,
                    double& log_mult) const {
    double v = 0.0, num = 1.0, den = 1.0;
    int g = 1, run = 1;
    for (int i = 1; i <= len; ++i) {
      const bool same_group = i < len && state[i] == state[i - 1];
      if (same_group && y_[i] == y_[i - 1]) ++run;
      else { v -= lf_[run]; den *= fact_[run]; run = 1; }
      if (same_group) ++g;
      else { v += lf_[g]; num *= fact_[g]; g = 1; }
    }
    mult = num / den;   // an integer, exact while num < 2^53
    log_mult = v;
  }

  // Last two columns of a state r with a units in the first of them.
  // cell_[k * w + b] holds, for rows k.. sharing b units: hi and lo,
  // the exact max and min of sum_i h_i(y_i) with
  // h_i(y) = -log y! - log (r_i - y)! and sum_i y_i = b; and lmass,
  // the log of the sum over those completions of exp(sum_i h_i(y_i)),
  // which is log C(R_k, b) - sum_{i >= k} log r_i!.
  void two_column_finish(const int* r, int a, const std::vector<Class>& cl,
                         double& p) {
    const int w = a + 1;
    width_ = w;
    suffix_[m_] = 0;
    sumlf_[m_] = 0.0;
    for (int i = m_ - 1; i >= 0; --i) {
      suffix_[i] = suffix_[i + 1] + r[i];
      sumlf_[i] = sumlf_[i + 1] + lf_[r[i]];
    }
    cell_.assign((m_ + 1) * w, {-INFINITY, INFINITY, -INFINITY});
    cell_[m_ * w] = {0.0, 0.0, 0.0};
    for (int k = m_ - 1; k >= 0; --k) {
      const int bmax = std::min(a, suffix_[k]);
      for (int b = std::max(0, a - (suffix_[0] - suffix_[k])); b <= bmax;
           ++b) {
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
    finish_dfs(r, 0, a, 0.0, cl, p);
  }

  void finish_dfs(const int* r, int k, int b, double past,
                  const std::vector<Class>& cl, double& p) {
    const int w = width_;
    const Cell& here = cell_[k * w + b];
    const size_t s = upper_q(cl, room_ - past - here.hi);
    const size_t u = upper_q(cl, room_ - past - here.lo);
    if (s == u) {
      if (s > 0) p += std::exp(cum_[s] + log_k_ + past + here.lmass);
      return;
    }
    const int ylo = std::max(0, b - suffix_[k + 1]);
    const int yhi = std::min(r[k], b);
    if (k == m_ - 2) {
      for (int y = ylo; y <= yhi; ++y) {
        const double v = past - lf_[y] - lf_[r[k] - y] - lf_[b - y] -
                         lf_[r[k + 1] - (b - y)];
        const size_t t = upper_q(cl, room_ - v);
        if (t > 0) p += std::exp(cum_[t] + log_k_ + v);
      }
      return;
    }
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
// [[Rcpp::export(name = "v5r_exch", rng = false)]]
SEXP v5r_exch_cpp(IntegerMatrix dat, bool stats = false) {
  std::vector<int> rows, cols;
  if (!margins(dat, rows, cols))
    return stats ? (SEXP)List::create(_["p"] = 1.0) : wrap(1.0);
  BoundNetwork2 net(rows, cols, dat);
  const double p = net.p_value();
  if (!stats) return wrap(p);
  return List::create(_["p"] = p,
    _["layers"] = DataFrame::create(
      _["built"] = net.built_, _["reached"] = net.reached_,
      _["classes"] = net.classes_, _["carried"] = net.carried_));
}

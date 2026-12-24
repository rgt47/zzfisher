// rxc_net_prod.cpp
//
// Fisher's exact test for r x c tables: the algorithm of
// rxc_net_tree.cpp (same states, bounds and two tree steps), computed
// with products of probabilities instead of sums of logarithms.
//
// Column j is filled given what the rows have left. The factor of a
// cell is the binomial probability
//
//   B_j(s, y) = C(s, y) p^y (1 - p)^(s - y),
//
// where s is what the row has left, y the cell, and p the share of
// column j in the total of columns j, j+1, ... . Along a row the
// factors telescope to row! / prod(cell!) times powers of p and 1 - p
// whose exponents depend only on the margins. So the product over a
// table is proportional to its probability, and it does not matter
// that the rows of a state are reordered.
//
// The factors also give the closed-form sums without logarithms. The
// sum over all completions of a state is the same for every state of a
// layer (mass_), and the sum over the rest of a column is again a
// binomial probability (Vandermonde's convolution).
//
// Classes whose products agree to 1e-12 are merged, and the count is
// rescaled so that count times product is kept. The p-value is added
// up with a compensated sum: a table can need millions of additions.
//
// Limits. Products underflow when the observed table is extremely
// improbable, and the binomial tables grow with the total. In both
// cases the kernel stops with 'out of range'; .net_prod() in
// R/dispatch.R then calls rxc_net_tree, which works with logarithms.

#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

using namespace Rcpp;

namespace {

const double TIE_TOL = 3.45254e-7;
const double MERGE_TOL = 1e-12;
// State keys pack the rows into 64 bits, and the per-row scratch
// arrays have this size.
const int MAX_ROWS = 64;

// Longest run of carried classes inserted one at a time (merge_run).
const size_t INSERT_MAX = 512;

// Smallest observed product accepted, and most entries allowed in the
// binomial tables (8 bytes each).
const double T_MIN = 1e-250;
const double MAX_ENTRIES = 2e7;

// q: product of the cell factors of the partial tables in the class;
// count: their number.
struct Class { double q; double count; };

// Compensated sum: the running error of each addition is kept.
struct Sum {
  double s = 0.0, e = 0.0;
  void operator+=(double x) {
    const double t = s + x, z = t - s;
    e += (s - (t - z)) + (x - z);
    s = t;
  }
  double value() const { return s + e; }
};

struct Future {
  double hi, lo;   // bounds on the future weight
};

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

class ProductNetwork {
 public:
  ProductNetwork(const std::vector<int>& rows, const std::vector<int>& cols,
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
    make_tables(dat);
  }

  double p_value() {
    Layer cur, next;
    const int root = state_id(cur, 0, rows_.data());   // rows_ is ascending
    cur.classes[root].push_back({1.0, 1.0});
    const int last = c_ - 1;

    for (int col = 0; col < last; ++col) {
      for (size_t id = 0; id < cur.n; ++id) {
        std::vector<Class>& cl = cur.classes[id];
        if (cl.empty()) continue;
        if ((++ticks_ & 1023) == 0) Rcpp::checkUserInterrupt();
        reached_[col] += 1;
        classes_[col] += cl.size();
        cum_.assign(cl.size() + 1, 0.0);
        for (size_t k = 0; k < cl.size(); ++k) {
          if (!std::isfinite(cl[k].count))
            Rcpp::stop("class count overflow");
          cum_[k + 1] = cum_[k] + cl[k].count * cl[k].q;
        }
        // cur is not resized while it is processed: new states go to
        // next.
        const int* state = &cur.state[id * m_];
        if (col + 1 == last) {
          two_column_finish(state, cols_[col], cl);
          continue;
        }
        for_each_fill(state, col, cl, [&](double w, double mult) {
          for (int r = 0; r < m_; ++r) child_[r] = state[r] - y_[r];
          std::sort(child_, child_ + m_);
          const int cid = state_id(next, col + 1, child_);
          classify(col + 1, next.future[cid], next.classes[cid], cl, w, mult);
        });
      }
      cur.reset();
      std::swap(cur, next);
    }
    return std::min(p_.value() / mass_[0], 1.0);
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
  double t_;                      // product of the observed table, with
                                  // the tie tolerance
  Sum p_;
  // Per column j, with k = c_ - j columns left:
  std::vector<int> N_;            // total of columns j..
  std::vector<std::vector<double>> B_;   // B_j(s, y); rows of cols_[j] + 1
  std::vector<std::vector<double>> E_;   // E_j[v]: even_split(v, k), as
                                         // v! / prod(part!) / k^v
  std::vector<std::vector<double>> U_;   // a placed cell y with s - y
                                         // split evenly, on the same scale
  std::vector<double> mass_;      // sum over the completions of a state
  std::vector<double> logA_;      // log of the constant that turns
                                  // prod(row! / prod(cell!)) into B's scale
  std::vector<double> K_;         // turns products of E_, U_ into B's scale
  // Scratch, reused across states and fills.
  int y_[MAX_ROWS], child_[MAX_ROWS], suffix_[MAX_ROWS + 1];
  std::vector<double> cum_;
  double sufup_[MAX_ROWS + 1];    // product of E_ over rows i..
  double tb_ = 0.0;               // cut for the bound in fill()
  struct Cell { double hi, lo; };
  std::vector<Cell> cell_;        // two_column_finish
  int width_ = 0;
  unsigned ticks_ = 0;   // states processed, for the interrupt check
  unsigned fill_ticks_ = 0;   // calls of fill(), likewise
  std::vector<Class> buf_;

  // Fills the tables described at the member list, and t_.
  void make_tables(const IntegerMatrix& dat) {
    N_.assign(c_ + 1, 0);
    for (int j = c_ - 1; j >= 0; --j) N_[j] = N_[j + 1] + cols_[j];
    double entries = 0.0;
    for (int j = 0; j < c_ - 1; ++j)
      entries += (N_[j] + 1.0) * (cols_[j] + 1.0);
    if (entries > MAX_ENTRIES) Rcpp::stop("table out of range for products");
    B_.resize(c_ - 1); U_.resize(c_ - 1); E_.resize(c_ - 1);
    mass_.assign(c_, 1.0); logA_.assign(c_, 0.0); K_.assign(c_, 1.0);
    const int rm = rows_.back();
    for (int j = c_ - 2; j >= 0; --j) {
      binom(B_[j], N_[j], cols_[j], (double)cols_[j] / N_[j],
            (double)N_[j + 1] / N_[j]);
      mass_[j] = mass_[j + 1] * at(B_[j], j, N_[j], cols_[j]);
    }
    for (int j = 0; j < c_; ++j) {
      const int k = c_ - j;
      double lk = 0.0;
      for (int t = j; t < c_; ++t) {
        logA_[j] += cols_[t] * (lg_[cols_[t]] - lg_[N_[j]]);
        lk += cols_[t] * std::log((double)cols_[t] * k / N_[j]);
      }
      K_[j] = std::exp(lk);
    }
    for (int j = 0; j < c_ - 2; ++j) {
      const int k = c_ - j;
      even(E_[j], rm, k);
      std::vector<double> next;
      even(next, rm, k - 1);
      binom(U_[j], rm, cols_[j], 1.0 / k, (k - 1.0) / k);
      for (int s = 0; s <= rm; ++s)
        for (int y = 0; y <= std::min(s, cols_[j]); ++y)
          U_[j][(size_t)s * (cols_[j] + 1) + y] *= next[s - y];
    }
    double lt = logA_[0];
    for (int v : rows_) lt += lf_[v];
    for (int v : dat) lt -= lf_[v];
    t_ = std::exp(lt) * (1.0 + TIE_TOL);
    if (t_ < T_MIN) Rcpp::stop("table out of range for products");
  }

  // C(s, y) p^y q^(s-y) for s <= smax, y <= cmax, by Pascal's rule.
  static void binom(std::vector<double>& b, int smax, int cmax, double p,
                    double q) {
    const size_t w = cmax + 1;
    b.assign((smax + 1) * w, 0.0);
    b[0] = 1.0;
    for (int s = 1; s <= smax; ++s) {
      double* now = &b[s * w];
      const double* old = now - w;
      now[0] = q * old[0];
      for (int y = 1; y <= std::min(s, cmax); ++y)
        now[y] = p * old[y - 1] + q * old[y];
    }
  }
  // v! / (even split of v over k cells)! / k^v
  static void even(std::vector<double>& e, int vmax, int k) {
    e.assign(vmax + 1, 1.0);
    for (int v = 0; v < vmax; ++v)
      e[v + 1] = e[v] * (v + 1) / ((double)k * (v / k + 1));
  }
  double at(const std::vector<double>& b, int j, int s, int y) const {
    return b[(size_t)s * (cols_[j] + 1) + y];
  }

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
    const size_t s_end = upper_q(cl, t_ / (w * f.hi));
    const size_t u_beg = upper_q(cl, t_ / (w * f.lo));
    if (s_end > 0) p_ += mult * cum_[s_end] * w * mass_[ccol];
    if (u_beg > s_end) {
      merge_run(dst, cl, s_end, u_beg, w, mult);
      carried_[ccol] += u_beg - s_end;
    }
  }

  // Bounds on the future of a state r (ascending) with columns col..
  // left; see rxc_net_lazy.cpp for their derivation. They are computed
  // once per state, in logarithms, and then exponentiated.
  Future future_bounds(int col, const int* r) const {
    Future f;
    double base = logA_[col];
    for (int i = 0; i < m_; ++i) base += lf_[r[i]];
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
    f.lo = std::exp(std::max(lo_a, lo_b) + base);
    f.hi = std::exp(f.hi + base);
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

  // Calls f(w, mult) for every fill y_ of column col, up to
  // symmetry among rows with equal residual totals; mult is the
  // number of fills the representative y_ stands for. Fills are built
  // row by row, and a partial fill whose every completion puts every
  // class of cl in S is settled at once (see fill).
  template <class F>
  void for_each_fill(const int* state, int col, const std::vector<Class>& cl,
                     F f) {
    suffix_[m_] = 0;
    sufup_[m_] = 1.0;
    for (int i = m_ - 1; i >= 0; --i) {
      suffix_[i] = suffix_[i + 1] + state[i];
      sufup_[i] = sufup_[i + 1] * E_[col][state[i]];
    }
    tb_ = t_ / K_[col] / cl.back().q;
    if (tb_ < 1e-290) tb_ = -1.0;   // near underflow: settle no group
    fill(0, col, cols_[col], 1.0, 1.0, state, cl, f);
  }

  // Rows 0..i-1 of the column are placed, with product w; up bounds
  // the product once their residuals are split evenly over the later
  // columns. At the start of a group of tied rows, the even split of
  // rows i.. over all remaining columns bounds every completion. If the
  // largest class is in S even then, all classes are, for every
  // completion. The sum over the completions is a binomial probability
  // for the rest of the column (Vandermonde's convolution) times
  // the mass of the later columns.
  template <class F>
  void fill(int i, int col, int left, double w, double up,
            const int* state, const std::vector<Class>& cl, F& f) {
    // One column can have tens of millions of fills on a table with
    // large totals, so the check between states is not enough.
    if ((++fill_ticks_ & 0xFFFF) == 0) Rcpp::checkUserInterrupt();
    if (i == m_) {
      if (left == 0) {
        const double mult = multiplicity(state, m_);
        if (up <= tb_) p_ += mult * cum_.back() * w * mass_[col + 1];
        else f(w, mult);
      }
      return;
    }
    if (i > 0 && state[i] != state[i - 1] && up * sufup_[i] <= tb_) {
      p_ += multiplicity(state, i) * cum_.back() * w * mass_[col + 1] *
            at(B_[col], col, suffix_[i], left);
      return;
    }
    const int lo = std::max(0, left - suffix_[i + 1]);
    int hi = std::min(state[i], left);
    if (i > 0 && state[i] == state[i - 1]) hi = std::min(hi, y_[i - 1]);
    const size_t row = (size_t)state[i] * (cols_[col] + 1);
    const double *b = &B_[col][row], *u = &U_[col][row];
    for (int v = lo; v <= hi; ++v) {
      y_[i] = v;
      fill(i + 1, col, left - v, w * b[v], up * u[v], state, cl, f);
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
  // cell_[k * w + b] holds, for rows k.. sharing b units, the exact
  // largest and smallest product over their cells. The sum of those
  // products is B(suffix_[k], b).
  void two_column_finish(const int* r, int a, const std::vector<Class>& cl) {
    const int w = a + 1;
    width_ = w;
    suffix_[m_] = 0;
    for (int i = m_ - 1; i >= 0; --i) suffix_[i] = suffix_[i + 1] + r[i];
    cell_.assign((m_ + 1) * w, {0.0, INFINITY});
    cell_[m_ * w] = {1.0, 1.0};
    for (int k = m_ - 1; k >= 0; --k) {
      const double* g = &B_[c_ - 2][(size_t)r[k] * w];
      const int bmax = std::min(a, suffix_[k]);
      for (int b = std::max(0, a - (suffix_[0] - suffix_[k])); b <= bmax;
           ++b) {
        double vh = 0.0, vl = INFINITY;
        const int ylo = std::max(0, b - suffix_[k + 1]);
        const int yhi = std::min(r[k], b);
        for (int y = ylo; y <= yhi; ++y) {
          vh = std::max(vh, g[y] * cell_[(k + 1) * w + b - y].hi);
          vl = std::min(vl, g[y] * cell_[(k + 1) * w + b - y].lo);
        }
        cell_[k * w + b] = {vh, vl};
      }
    }
    finish_dfs(r, 0, a, 1.0, cl);
  }

  void finish_dfs(const int* r, int k, int b, double past,
                  const std::vector<Class>& cl) {
    const int w = width_;
    const std::vector<double>& B = B_[c_ - 2];
    const Cell& here = cell_[k * w + b];
    const size_t s = upper_q(cl, t_ / (past * here.hi));
    const size_t u = upper_q(cl, t_ / (past * here.lo));
    if (s == u) {
      if (s > 0) p_ += cum_[s] * past * B[(size_t)suffix_[k] * w + b];
      return;
    }
    const int ylo = std::max(0, b - suffix_[k + 1]);
    const int yhi = std::min(r[k], b);
    const double* g = &B[(size_t)r[k] * w];
    if (k == m_ - 2) {
      const double* g2 = &B[(size_t)r[k + 1] * w];
      for (int y = ylo; y <= yhi; ++y) {
        const double v = past * g[y] * g2[b - y];
        const size_t t = upper_q(cl, t_ / v);
        if (t > 0) p_ += cum_[t] * v;
      }
      return;
    }
    for (int y = ylo; y <= yhi; ++y)
      finish_dfs(r, k + 1, b - y, past * g[y], cl);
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

  static double rescale(double count, double from, double to) {
    return from == to ? count : count * (from / to);   // also for 0 and 0
  }

  // Merges the run cl[b, e), times w and with counts times mult, into
  // the sorted classes v, combining classes whose q agree
  // to MERGE_TOL with the first of their group. A short run is
  // inserted class by class; each insertion moves the tail of v, so
  // the run length is also capped, or long runs into long lists (two
  // rows, many columns) cost quadratic time. Any cap from 128 to 2048
  // gave the same times.
  void merge_run(std::vector<Class>& v, const std::vector<Class>& cl,
                 size_t b, size_t e, double w, double mult) {
    if (4 * (e - b) < v.size() && e - b <= INSERT_MAX) {
      for (; b < e; ++b) {
        const Class x = {cl[b].q * w, cl[b].count * mult};
        const size_t pos = upper_q(v, x.q);
        if (pos > 0 && x.q - v[pos - 1].q <= MERGE_TOL * x.q) {
          v[pos - 1].count += rescale(x.count, x.q, v[pos - 1].q);
        } else if (pos < v.size() && v[pos].q - x.q <= MERGE_TOL * x.q) {
          v[pos].count = rescale(v[pos].count, v[pos].q, x.q) + x.count;
          v[pos].q = x.q;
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
      if (b == e || (a < v.size() && v[a].q <= cl[b].q * w)) x = v[a++];
      else { x = {cl[b].q * w, cl[b].count * mult}; ++b; }
      if (!buf_.empty() && x.q - buf_.back().q <= MERGE_TOL * x.q)
        buf_.back().count += rescale(x.count, x.q, buf_.back().q);
      else
        buf_.push_back(x);
    }
    v.swap(buf_);
  }
};

// Bits needed to hold the largest value of a margin in a state key.
int key_bits(const std::vector<int>& v) {
  const int mx = *std::max_element(v.begin(), v.end());
  int b = 1;
  while ((int64_t{1} << b) <= mx) ++b;
  return b;
}

// Nonzero margins of dat, both ascending, with the margin that forms
// the states as rows. That is the shorter margin, as in FEXACT, unless
// the longer one is longer by one to three totals and at least three
// of its totals repeat: sorted states then merge more permutations,
// and on such tables the longer margin took a median of a third of
// the time (development and held-out tables). The switch is skipped when
// the longer margin would not fit the 64-bit state key.
// Returns false when the test is trivial (fewer than two nonzero rows
// or columns).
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
  const int gap = (int)(cols.size() - rows.size());
  int repeats = 0;   // cols is sorted, so repeats are adjacent
  for (size_t j = 1; j < cols.size(); ++j) repeats += cols[j] == cols[j - 1];
  if (gap >= 1 && gap <= 3 && repeats >= 3 &&
      cols.size() <= (size_t)MAX_ROWS &&
      key_bits(cols) * (int)cols.size() <= 64)
    std::swap(rows, cols);
  return true;
}

}  // namespace

// With stats = TRUE, returns a list: the p-value and, per layer, the
// states built and reached, classes after merging and classes
// carried in (the last layer stores no states, so its counts are 0).
// [[Rcpp::export(name = ".rxc_net_prod_cpp", rng = false)]]
SEXP rxc_net_prod_cpp(IntegerMatrix dat, bool stats = false) {
  std::vector<int> rows, cols;
  if (!margins(dat, rows, cols))
    return stats ? (SEXP)List::create(_["p"] = 1.0) : wrap(1.0);
  ProductNetwork net(rows, cols, dat);
  const double p = net.p_value();
  if (!stats) return wrap(p);
  return List::create(_["p"] = p,
    _["layers"] = DataFrame::create(
      _["built"] = net.built_, _["reached"] = net.reached_,
      _["classes"] = net.classes_, _["carried"] = net.carried_));
}

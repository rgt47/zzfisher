// rxc_net_g2.cpp
//
// Prototype for paper G (docs/g2_network_design_2026-11-27.md): the
// version 5 network (src/rxc_net_bound2.cpp) for exact tests ordered
// by a statistic that is a sum of one convex function over the cells,
// T(Y) = sum f(y_ij), with the tail T >= T_obs.
//
//   stat = "g2":     f(x) = x log x. With the totals fixed, ordering
//                    by T is ordering by the likelihood ratio G².
//   stat = "fisher": f(x) = log x!, Fisher's exact test. This must
//                    reproduce version 5 and fisher.test, and is the
//                    check that the split below changed nothing.
//
// The one structural change from version 5: there, a class of
// partial tables carries one number q that is both the statistic and
// the log-probability. Here a class carries q = -sum f over its
// cells (the statistic, sorted and merged on) and lw, the log of the
// summed probability weight of its partial tables. Every bound below
// is version 5's with log x! replaced by f where it bounds the
// statistic, and kept where it gives a probability mass.
//
// Three switches turn off the version 5 devices, for comparison with
// a network that has only the relaxation bounds of Valz and Thompson
// (1994), as SAS PROC FREQ documents for its exact tests:
//   exact2: exact two-column bounds (version 5 changes 3 and 8);
//   finish: the two-column finish (change 6);
//   group:  settling column fills in groups (change 7).
// With all three off, the last two columns are filled as layers like
// the others, and the last layer's bounds are exact (one completion).
//
// .g2_enum_cpp enumerates the whole reference set, for checking.
//
// Not part of the package: built with Rcpp::sourceCpp.

#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <string>
#include <vector>

using namespace Rcpp;

namespace {

const double TIE_TOL = 3.45254e-7;   // Fisher: relative, on P
const double STAT_TOL = 1e-7;        // G²: absolute, on T
const double MERGE_TOL = 1e-10;
const int MAX_ROWS = 64;

// q: -(sum of f over the class's cells), the statistic, sorted on;
// lw: log of the summed probability weight of its partial tables.
struct Class { double q; double lw; };

struct Future {
  double hi, lo;   // bounds on the future statistic (-sum f)
  double mass;     // log of the closed-form future probability mass
};

double log_add(double a, double b) {
  if (a == -INFINITY) return b;
  if (b == -INFINITY) return a;
  if (a < b) std::swap(a, b);
  return a + std::log1p(std::exp(b - a));
}

struct KeyTable {
  std::vector<uint64_t> keys;
  std::vector<int> ids;
  size_t mask = 0, used = 0;

  int find_or_add(uint64_t k, int next_id) {
    if (2 * (used + 1) > ids.size()) grow();
    size_t h = (size_t)((k * 0x9E3779B97F4A7C15ULL) >> 20) & mask;
    for (;;) {
      if (ids[h] < 0) {
        keys[h] = k;
        ids[h] = next_id;
        ++used;
        return next_id;
      }
      if (keys[h] == k) return ids[h];
      h = (h + 1) & mask;
    }
  }
  void reset() {
    std::fill(ids.begin(), ids.end(), -1);
    used = 0;
  }
  void grow() {
    std::vector<uint64_t> old_keys(std::max<size_t>(64, 2 * ids.size()), 0);
    std::vector<int> old_ids(old_keys.size(), -1);
    old_keys.swap(keys);
    old_ids.swap(ids);
    mask = ids.size() - 1;
    used = 0;
    for (size_t i = 0; i < old_ids.size(); ++i)
      if (old_ids[i] >= 0) find_or_add(old_keys[i], old_ids[i]);
  }
};

struct Layer {
  KeyTable key;
  std::vector<int> state;
  std::vector<Future> future;
  std::vector<std::vector<Class>> classes;
  size_t n = 0;

  void reset() {
    key.reset();
    state.clear();
    future.clear();
    n = 0;
  }
};

class StatNetwork {
 public:
  StatNetwork(const std::vector<int>& rows, const std::vector<int>& cols,
              const IntegerMatrix& dat, bool fisher, bool exact2,
              bool finish, bool group)
      : built_(cols.size(), 0), reached_(cols.size(), 0),
        classes_(cols.size(), 0), carried_(cols.size(), 0),
        rows_(rows), cols_(cols), m_((int)rows.size()),
        c_((int)cols.size()), exact2_(exact2), finish_(finish),
        group_(group) {
    bits_ = 1;
    while ((int64_t{1} << bits_) <= rows_.back()) ++bits_;
    if (m_ > MAX_ROWS || bits_ * m_ > 64)
      Rcpp::stop("table too large for 64-bit state keys");
    int n = 0;
    for (int v : rows_) n += v;
    lf_.assign(n + 2, 0.0);
    sf_.assign(n + 2, 0.0);
    double sum = 0.0, comp = 0.0;
    for (int v = 1; v <= n + 1; ++v) {
      const double lg = std::log((double)v);
      const double t = sum + lg;
      comp += (sum - t) + lg;
      sum = t;
      lf_[v] = sum + comp;
    }
    for (int v = 0; v <= n + 1; ++v)
      sf_[v] = fisher ? lf_[v] : (v > 1 ? v * std::log((double)v) : 0.0);
    fact_[0] = 1.0;
    for (int v = 1; v <= m_; ++v) fact_[v] = fact_[v - 1] * v;
    log_k_ = -lf_[n];
    for (int v : rows_) log_k_ += lf_[v];
    for (int v : cols_) log_k_ += lf_[v];
    // tail: q_total <= room_, i.e. T >= T_obs less the tolerance
    room_ = fisher ? std::log1p(TIE_TOL) : STAT_TOL;
    for (int v : dat) room_ -= sf_[v];
  }

  double p_value() {
    Layer cur, next;
    const int root = state_id(cur, 0, rows_.data());
    cur.classes[root].push_back({0.0, 0.0});
    const int last = c_ - 1;

    for (int col = 0; col < last; ++col) {
      for (size_t id = 0; id < cur.n; ++id) {
        std::vector<Class>& cl = cur.classes[id];
        if (cl.empty()) continue;
        if ((++ticks_ & 1023) == 0) Rcpp::checkUserInterrupt();
        reached_[col] += 1;
        classes_[col] += cl.size();
        cum_.assign(cl.size() + 1, -INFINITY);
        for (size_t k = 0; k < cl.size(); ++k)
          cum_[k + 1] = log_add(cum_[k], cl[k].lw + log_k_);
        const int* state = &cur.state[id * m_];
        if (finish_ && col + 1 == last) {
          two_column_finish(state, cols_[col], cl);
          continue;
        }
        for_each_fill(state, col, cl, [&](double ws, double wp, double mult) {
          for (int r = 0; r < m_; ++r) child_[r] = state[r] - y_[r];
          std::sort(child_, child_ + m_);
          const int cid = state_id(next, col + 1, child_);
          classify(col + 1, next.future[cid], next.classes[cid], cl, ws, wp,
                   mult);
        });
      }
      cur.reset();
      std::swap(cur, next);
    }
    return std::min(p_, 1.0);
  }

  std::vector<double> built_, reached_, classes_, carried_;

 private:
  const std::vector<int>& rows_;
  const std::vector<int>& cols_;
  int m_, c_, bits_;
  bool exact2_, finish_, group_;
  std::vector<double> lf_;   // log v!: probability
  std::vector<double> sf_;   // f(v): statistic
  double fact_[MAX_ROWS + 1];
  double log_k_, room_, p_ = 0.0;
  int y_[MAX_ROWS], child_[MAX_ROWS], suffix_[MAX_ROWS + 1];
  std::vector<double> cum_;
  std::vector<double> es_;
  int es_col_ = -1;
  double sufup_[MAX_ROWS + 1], tail_mass_ = 0.0;
  struct Cell { double hi, lo, lmass; };
  std::vector<Cell> cell_;
  double sumlf_[MAX_ROWS + 1];
  int width_ = 0;
  unsigned ticks_ = 0, fill_ticks_ = 0;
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

  void classify(int ccol, const Future& f, std::vector<Class>& dst,
                const std::vector<Class>& cl, double ws, double wp,
                double mult) {
    const size_t s_end = upper_q(cl, room_ - ws - f.hi);
    const size_t u_beg = upper_q(cl, room_ - ws - f.lo);
    if (s_end > 0) p_ += mult * std::exp(cum_[s_end] + wp + f.mass);
    if (u_beg > s_end) {
      merge_run(dst, cl, s_end, u_beg, ws, wp + std::log(mult));
      carried_[ccol] += u_beg - s_end;
    }
  }

  Future future_bounds(int col, const int* r) const {
    Future f;
    int total = 0;
    double mass = 0.0;
    for (int i = 0; i < m_; ++i) { total += r[i]; mass -= lf_[r[i]]; }
    for (int j = col; j < c_; ++j) mass -= lf_[cols_[j]];
    f.mass = mass + lf_[total];
    const int k = c_ - col;
    if (k == 2 && exact2_) {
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

  // max of sum f(y_t), sum y_t = total, 0 <= y_t <= caps_t (ascending):
  // f is convex with f(0) = 0, so fill the largest caps first.
  double concentrate(int total, const int* caps, int q) const {
    double v = 0.0;
    int rem = total;
    for (int t = q - 1; t >= 0; --t) {
      const int take = std::min(caps[t], rem);
      v += sf_[take];
      rem -= take;
      if (rem == 0) break;
    }
    return v;
  }

  // max of -sum f(y_t) under the same constraints: saturate small
  // caps, split the rest evenly.
  double water_fill(int total, const int* caps) const {
    double v = 0.0;
    int rem = total;
    for (int t = 0; t < m_; ++t) {
      const int left = m_ - t;
      const int level = rem / left;
      if (caps[t] <= level) {
        v -= sf_[caps[t]];
        rem -= caps[t];
      } else {
        const int extra = rem % left;
        return v - (double)(left - extra) * sf_[level] -
               (double)extra * sf_[level + 1];
      }
    }
    return rem == 0 ? v : -INFINITY;
  }

  double even_split(int total, int k) const {
    const int base = total / k, extra = total % k;
    return -((double)(k - extra) * sf_[base] + (double)extra * sf_[base + 1]);
  }

  // Exact max of sum_i -[f(y_i) + f(r_i - y_i)] with sum y_i = a: a
  // separable concave objective under one sum, so the proportional
  // start, greedy completion and single-unit exchanges reach the
  // optimum.
  double two_column_max(const int* r, int a) const {
    int y[MAX_ROWS];
    int64_t total = 0;
    for (int i = 0; i < m_; ++i) total += r[i];
    int rem = a;
    for (int i = 0; i < m_; ++i) {
      y[i] = (int)((int64_t)a * r[i] / total);
      rem -= y[i];
    }
    const auto val = [&](int i, int v) { return -sf_[v] - sf_[r[i] - v]; };
    const auto up = [&](int i) {
      return y[i] < r[i] ? val(i, y[i] + 1) - val(i, y[i]) : -INFINITY;
    };
    const auto down = [&](int j) {
      return y[j] > 0 ? val(j, y[j] - 1) - val(j, y[j]) : -INFINITY;
    };
    for (;;) {
      int bi = 0, bj = 0;
      for (int i = 1; i < m_; ++i) {
        if (up(i) > up(bi)) bi = i;
        if (down(i) > down(bj)) bj = i;
      }
      if (rem > 0) { ++y[bi]; --rem; continue; }
      if (bi == bj || up(bi) + down(bj) <= 1e-12) break;
      ++y[bi];
      --y[bj];
    }
    double v = 0.0;
    for (int i = 0; i < m_; ++i) v += val(i, y[i]);
    return v;
  }

  template <class F>
  void for_each_fill(const int* state, int col, const std::vector<Class>& cl,
                     F f) {
    const int k = c_ - col;
    if (es_col_ != col) {
      es_.resize(rows_.back() + 1);
      for (size_t v = 0; v < es_.size(); ++v)
        es_[v] = even_split((int)v, k - 1);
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
    fill(0, cols_[col], 0.0, 0.0, 0.0, 0.0, state, cl, f);
  }

  // Rows 0..i-1 placed: statistic ws and log-weight wp of the fill so
  // far; up bounds the statistic their residuals can still add in the
  // later columns (even split); lfs = sum log(residual!). As in
  // version 5, the group test asks whether the class with the largest
  // q stays in the tail for every completion; the mass added is a
  // probability, so it uses log x! throughout.
  template <class F>
  void fill(int i, int left, double ws, double wp, double up, double lfs,
            const int* state, const std::vector<Class>& cl, F& f) {
    if ((++fill_ticks_ & 0xFFFF) == 0) Rcpp::checkUserInterrupt();
    if (i == m_) {
      if (left == 0) {
        const double mult = multiplicity(state, m_);
        if (group_ && cl.back().q <= room_ - (ws + up))
          p_ += mult * std::exp(cum_.back() + wp + tail_mass_ - lfs);
        else
          f(ws, wp, mult);
      }
      return;
    }
    if (group_ && i > 0 && state[i] != state[i - 1] &&
        cl.back().q <= room_ - (ws + up + sufup_[i])) {
      p_ += multiplicity(state, i) *
            std::exp(cum_.back() + wp + tail_mass_ - lfs + lf_[suffix_[i]] -
                     lf_[left] - lf_[suffix_[i] - left] - sumlf_[i]);
      return;
    }
    const int lo = std::max(0, left - suffix_[i + 1]);
    int hi = std::min(state[i], left);
    if (i > 0 && state[i] == state[i - 1]) hi = std::min(hi, y_[i - 1]);
    for (int v = lo; v <= hi; ++v) {
      y_[i] = v;
      fill(i + 1, left - v, ws - sf_[v], wp - lf_[v],
           up + es_[state[i] - v], lfs + lf_[state[i] - v], state, cl, f);
    }
  }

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
    return num / den;
  }

  // Last two columns, a units in the first. cell_[k * w + b]: hi and lo
  // are the exact max and min of sum_{i >= k} -[f(y_i) + f(r_i - y_i)]
  // with sum y_i = b; lmass is the log probability mass of those
  // completions, as in version 5.
  void two_column_finish(const int* r, int a, const std::vector<Class>& cl) {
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
          const double h = -sf_[y] - sf_[r[k] - y];
          vh = std::max(vh, h + cell_[(k + 1) * w + b - y].hi);
          vl = std::min(vl, h + cell_[(k + 1) * w + b - y].lo);
        }
        cell_[k * w + b] = {vh, vl, lf_[suffix_[k]] - lf_[b] -
                            lf_[suffix_[k] - b] - sumlf_[k]};
      }
    }
    finish_dfs(r, 0, a, 0.0, 0.0, cl);
  }

  void finish_dfs(const int* r, int k, int b, double ps, double pp,
                  const std::vector<Class>& cl) {
    const int w = width_;
    const Cell& here = cell_[k * w + b];
    const size_t s = upper_q(cl, room_ - ps - here.hi);
    const size_t u = upper_q(cl, room_ - ps - here.lo);
    if (s == u) {
      if (s > 0) p_ += std::exp(cum_[s] + pp + here.lmass);
      return;
    }
    const int ylo = std::max(0, b - suffix_[k + 1]);
    const int yhi = std::min(r[k], b);
    if (k == m_ - 2) {
      for (int y = ylo; y <= yhi; ++y) {
        const int z = b - y;
        const double vs = ps - sf_[y] - sf_[r[k] - y] - sf_[z] -
                          sf_[r[k + 1] - z];
        const double vp = pp - lf_[y] - lf_[r[k] - y] - lf_[z] -
                          lf_[r[k + 1] - z];
        const size_t t = upper_q(cl, room_ - vs);
        if (t > 0) p_ += std::exp(cum_[t] + vp);
      }
      return;
    }
    for (int y = ylo; y <= yhi; ++y)
      finish_dfs(r, k + 1, b - y, ps - sf_[y] - sf_[r[k] - y],
                 pp - lf_[y] - lf_[r[k] - y], cl);
  }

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

  // Merges cl[b, e), with q shifted by ws and lw by lwadd, into the
  // sorted classes v; classes within MERGE_TOL in q are combined and
  // their weights added.
  void merge_run(std::vector<Class>& v, const std::vector<Class>& cl,
                 size_t b, size_t e, double ws, double lwadd) {
    buf_.clear();
    size_t a = 0;
    while (a < v.size() || b < e) {
      Class x;
      if (b == e || (a < v.size() && v[a].q <= cl[b].q + ws)) x = v[a++];
      else { x = {cl[b].q + ws, cl[b].lw + lwadd}; ++b; }
      if (!buf_.empty() && x.q - buf_.back().q < MERGE_TOL)
        buf_.back().lw = log_add(buf_.back().lw, x.lw);
      else
        buf_.push_back(x);
    }
    v.swap(buf_);
  }
};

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
    int s = 0;
    for (int i = 0; i < dat.nrow(); ++i) s += dat(i, j);
    if (s > 0) cols.push_back(s);
  }
  if (rows.size() < 2 || cols.size() < 2) return false;
  if (rows.size() > cols.size()) std::swap(rows, cols);
  std::sort(rows.begin(), rows.end());
  std::sort(cols.begin(), cols.end());
  return true;
}

// Complete enumeration, column by column, for checking.
struct Enum {
  std::vector<int> r, c;
  std::vector<double> lf, sf;
  int m, k;
  double room, log_k, p = 0.0, n_tables = 0.0;
  std::vector<int> res;

  void col(int j, double s, double lp) {
    if (j == k - 1) {
      for (int i = 0; i < m; ++i) { s += sf[res[i]]; lp -= lf[res[i]]; }
      n_tables += 1.0;
      if (-s <= room) p += std::exp(lp + log_k);
      return;
    }
    cell(j, 0, c[j], s, lp);
  }
  void cell(int j, int i, int left, double s, double lp) {
    if (i == m - 1) {
      if (left > res[i]) return;
      res[i] -= left;
      col(j + 1, s + sf[left], lp - lf[left]);
      res[i] += left;
      return;
    }
    const int hi = std::min(res[i], left);
    for (int v = 0; v <= hi; ++v) {
      res[i] -= v;
      cell(j, i + 1, left - v, s + sf[v], lp - lf[v]);
      res[i] += v;
    }
  }
};

}  // namespace

// [[Rcpp::export(name = ".rxc_net_g2_cpp", rng = false)]]
SEXP rxc_net_g2_cpp(IntegerMatrix dat, std::string stat = "g2",
                    bool exact2 = true, bool finish = true,
                    bool group = true, bool stats = false) {
  if (stat != "g2" && stat != "fisher")
    Rcpp::stop("stat must be 'g2' or 'fisher'");
  std::vector<int> rows, cols;
  if (!margins(dat, rows, cols))
    return stats ? (SEXP)List::create(_["p"] = 1.0) : wrap(1.0);
  StatNetwork net(rows, cols, dat, stat == "fisher", exact2, finish, group);
  const double p = net.p_value();
  if (!stats) return wrap(p);
  return List::create(_["p"] = p,
    _["layers"] = DataFrame::create(
      _["built"] = net.built_, _["reached"] = net.reached_,
      _["classes"] = net.classes_, _["carried"] = net.carried_));
}

// [[Rcpp::export(name = ".g2_enum_cpp", rng = false)]]
List g2_enum_cpp(IntegerMatrix dat, std::string stat = "g2") {
  const bool fisher = stat == "fisher";
  Enum e;
  e.m = dat.nrow();
  e.k = dat.ncol();
  int n = 0;
  for (int i = 0; i < e.m; ++i) {
    int s = 0;
    for (int j = 0; j < e.k; ++j) s += dat(i, j);
    e.r.push_back(s);
    n += s;
  }
  for (int j = 0; j < e.k; ++j) {
    int s = 0;
    for (int i = 0; i < e.m; ++i) s += dat(i, j);
    e.c.push_back(s);
  }
  e.lf.assign(n + 2, 0.0);
  e.sf.assign(n + 2, 0.0);
  for (int v = 1; v <= n + 1; ++v) e.lf[v] = std::lgamma(v + 1.0);
  for (int v = 0; v <= n + 1; ++v)
    e.sf[v] = fisher ? e.lf[v] : (v > 1 ? v * std::log((double)v) : 0.0);
  e.log_k = -e.lf[n];
  for (int v : e.r) e.log_k += e.lf[v];
  for (int v : e.c) e.log_k += e.lf[v];
  e.room = fisher ? std::log1p(TIE_TOL) : STAT_TOL;
  for (int v : dat) e.room -= e.sf[v];
  e.res = e.r;
  e.col(0, 0.0, 0.0);
  return List::create(_["p"] = e.p, _["n_tables"] = e.n_tables);
}

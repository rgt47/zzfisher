// rxc_net_simple2.cpp
//
// Second version of rxc_net_simple.cpp: the same algorithm and the
// same five facts (see that file), with three changes that remove
// repeated work but keep the structure.
//
// A. Build the graph once. The first pass visits every reachable
//    state, gives it an integer id, and stores its exact extremes,
//    its future mass, and its outgoing transitions (child id and
//    log-weight of the column fill). The forward pass then walks
//    these arrays; it never re-enumerates a column or hashes a state.
//
// B. Classify classes in bulk. The classes at a state are kept
//    sorted by accumulated log-weight q. For a given transition, the
//    classes wholly in S are those with q below one cutoff, and those
//    wholly outside S have q above another. Two binary searches find
//    the cutoffs, and a running log-sum over the sorted classes gives
//    the S mass in one step. Only the classes between the cutoffs are
//    carried forward.
//
// C. Integer ids replace hashed state vectors everywhere except in
//    the one map used while building the graph.

#include <Rcpp.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <unordered_map>
#include <vector>

using namespace Rcpp;

namespace {

const double TIE_TOL = 3.45254e-7;
const double MERGE_TOL = 1e-10;

using RowState = std::vector<int>;   // residual row totals, sorted

struct RowStateHash {
  size_t operator()(const RowState& r) const {
    size_t h = 1469598103934665603ULL;
    for (int v : r) h = (h ^ (size_t)v) * 1099511628211ULL;
    return h;
  }
};

struct Arc { int child; double w; };   // w = -sum log(y!) of the fill

struct Node {
  double hi = 0.0, lo = 0.0;   // extremes of the future log-weight
  double mass = 0.0;           // log of the future mass (fact 3)
  std::vector<Arc> arcs;
};

struct Class { double q; double log_count; };

double log_add(double a, double b) {
  if (a == -INFINITY) return b;
  if (b == -INFINITY) return a;
  if (a < b) std::swap(a, b);
  return a + std::log1p(std::exp(b - a));
}

class FisherNetwork {
 public:
  FisherNetwork(const std::vector<int>& rows, const std::vector<int>& cols,
                double log_p_obs)
      : rows_(rows), cols_(cols), seen_(cols.size()),
        layer_(cols.size()) {
    int n = 0;
    for (int v : rows_) n += v;
    lf_.assign(n + 1, 0.0);
    for (int v = 1; v <= n; ++v) lf_[v] = lf_[v - 1] + std::log((double)v);
    log_k_ = -lf_[n];
    for (int v : rows_) log_k_ += lf_[v];
    for (int v : cols_) log_k_ += lf_[v];
    log_thresh_ = log_p_obs + std::log1p(TIE_TOL);
  }

  // Diagnostics, filled by p_value().
  double t_build = 0.0, t_forward = 0.0;
  double n_arcs = 0.0, n_carried = 0.0, n_reached = 0.0;
  size_t n_nodes() const { return nodes_.size(); }

  double p_value() {
    RowState start = rows_;
    std::sort(start.begin(), start.end());
    const auto t0 = std::chrono::steady_clock::now();
    const int root = build(0, start);          // change A
    const auto t1 = std::chrono::steady_clock::now();
    t_build = std::chrono::duration<double>(t1 - t0).count();
    for (const Node& nd : nodes_) n_arcs += nd.arcs.size();

    const int c = (int)cols_.size();
    std::vector<std::vector<Class>> classes(nodes_.size());
    classes[root].push_back({0.0, 0.0});
    double p = 0.0;

    for (int col = 0; col < c - 1; ++col) {
      for (int id : layer_[col]) {
        std::vector<Class>& cl = classes[id];
        if (cl.empty()) continue;
        merge_classes(cl);
        n_reached += 1.0;
        n_carried += cl.size();
        // Running log-sum of exp(log_count + q) over the sorted
        // classes, for the bulk S mass (change B).
        std::vector<double> cum(cl.size() + 1, -INFINITY);
        for (size_t k = 0; k < cl.size(); ++k)
          cum[k + 1] = log_add(cum[k], cl[k].log_count + cl[k].q);
        for (const Arc& a : nodes_[id].arcs) {
          const Node& ch = nodes_[a.child];
          const double base = log_k_ + a.w;
          // q <= s_cut: most probable completion is still in S.
          const double s_cut = log_thresh_ - base - ch.hi;
          // q > u_cut: least probable completion is outside S.
          const double u_cut = log_thresh_ - base - ch.lo;
          const size_t s_end = upper_q(cl, s_cut);
          const size_t u_beg = upper_q(cl, u_cut);
          if (s_end > 0) p += std::exp(cum[s_end] + base + ch.mass);
          for (size_t k = s_end; k < u_beg; ++k)
            classes[a.child].push_back({cl[k].q + a.w, cl[k].log_count});
        }
        std::vector<Class>().swap(cl);        // free this state's classes
      }
    }
    t_forward = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - t1).count();
    return std::min(p, 1.0);
  }

 private:
  std::vector<int> rows_, cols_;
  std::vector<double> lf_;
  double log_k_, log_thresh_;
  std::vector<Node> nodes_;
  std::vector<std::unordered_map<RowState, int, RowStateHash>> seen_;
  std::vector<std::vector<int>> layer_;   // node ids by column

  // Returns the id of the state whose next column to fill is `col`,
  // building it and everything below it on first visit (facts 2, 3).
  int build(int col, const RowState& state) {
    auto it = seen_[col].find(state);
    if (it != seen_[col].end()) return it->second;
    const int id = (int)nodes_.size();
    nodes_.emplace_back();
    seen_[col][state] = id;
    layer_[col].push_back(id);

    int total = 0;
    double mass = 0.0;
    for (int r : state) { total += r; mass -= lf_[r]; }
    for (size_t k = col; k < cols_.size(); ++k) mass -= lf_[cols_[k]];
    nodes_[id].mass = mass + lf_[total];

    if (col == (int)cols_.size() - 1) {
      // The last column is determined: it equals the residual rows.
      double v = 0.0;
      for (int r : state) v -= lf_[r];
      nodes_[id].hi = nodes_[id].lo = v;
      return id;
    }
    double hi = -INFINITY, lo = INFINITY;
    std::vector<Arc> arcs;
    for_each_column_fill(state, cols_[col],
        [&](const std::vector<int>& y, double w) {
      RowState child = state;
      for (size_t i = 0; i < child.size(); ++i) child[i] -= y[i];
      std::sort(child.begin(), child.end());
      const int cid = build(col + 1, child);
      hi = std::max(hi, w + nodes_[cid].hi);
      lo = std::min(lo, w + nodes_[cid].lo);
      arcs.push_back({cid, w});
    });
    // nodes_ may have grown during the recursion; index, do not hold
    // a reference across it.
    nodes_[id].hi = hi;
    nodes_[id].lo = lo;
    nodes_[id].arcs = std::move(arcs);
    return id;
  }

  template <class F>
  void for_each_column_fill(const RowState& state, int total, F f) const {
    const int m = (int)state.size();
    std::vector<int> suffix(m + 1, 0);
    for (int i = m - 1; i >= 0; --i) suffix[i] = suffix[i + 1] + state[i];
    std::vector<int> y(m, 0);
    fill_row(0, total, 0.0, state, suffix, y, f);
  }

  template <class F>
  void fill_row(int i, int left, double w, const RowState& state,
                const std::vector<int>& suffix, std::vector<int>& y,
                F& f) const {
    const int m = (int)state.size();
    if (i == m) {
      if (left == 0) f(y, w);
      return;
    }
    const int lo = std::max(0, left - suffix[i + 1]);
    const int hi = std::min(state[i], left);
    for (int v = lo; v <= hi; ++v) {
      y[i] = v;
      fill_row(i + 1, left - v, w - lf_[v], state, suffix, y, f);
    }
    y[i] = 0;
  }

  // Number of classes with q <= cut (classes sorted by q).
  static size_t upper_q(const std::vector<Class>& cl, double cut) {
    return std::upper_bound(cl.begin(), cl.end(), cut,
        [](double v, const Class& k) { return v < k.q; }) - cl.begin();
  }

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

// [[Rcpp::export(name = ".rxc_net_simple2_cpp")]]
double rxc_net_simple2_cpp(IntegerMatrix dat, bool stats = false) {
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
  if (rows.size() < 2 || cols.size() < 2) return 1.0;

  int n = 0;
  for (int v : rows) n += v;
  double log_p_obs = -std::lgamma(n + 1.0);
  for (int v : rows) log_p_obs += std::lgamma(v + 1.0);
  for (int v : cols) log_p_obs += std::lgamma(v + 1.0);
  for (int i : keep_r)
    for (int j : keep_c) log_p_obs -= std::lgamma(dat(i, j) + 1.0);

  if (rows.size() > cols.size()) std::swap(rows, cols);

  FisherNetwork net(rows, cols, log_p_obs);
  const double p = net.p_value();
  if (stats)
    Rcpp::Rcout << "nodes " << net.n_nodes() << " arcs " << net.n_arcs
                << " reached " << net.n_reached << " classes "
                << net.n_carried << " build_ms " << 1e3 * net.t_build
                << " forward_ms " << 1e3 * net.t_forward << "\n";
  return p;
}

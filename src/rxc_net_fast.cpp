// rxc_net_fast.cpp
//
// Third version of the readable network kernel (rxc_net_simple.cpp,
// whose header explains the algorithm). Same five facts, tuned for
// speed with four changes:
//
// A. Integer state keys. A state (residual row totals, sorted) is
//    packed into one 64-bit integer, so hashing and copying a state
//    is a single word.
//
// B. Transitions stored once, enumerated up to row symmetry. Rows
//    with equal residual totals are interchangeable, so fills that
//    only permute values among such rows reach the same state with
//    the same weight. Only non-increasing fills within each group of
//    equal rows are generated, each with its multiplicity
//    g! / prod(run!). Transitions to the same child with the same
//    weight are then merged.
//
// C. Interval scan over a state's transitions. Transitions are kept
//    sorted by w + hi(child). For the classes at a state, those
//    transitions that put even the largest class weight in S form a
//    prefix, whose total is read from a precomputed prefix sum. Only
//    the remaining transitions are scanned, with two binary searches
//    over the sorted classes as before.
//
// D. Column order. Columns are processed in ascending order of their
//    totals, and by default the shorter margin becomes the rows.
//    Neither choice changes the p-value.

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

struct Arc {
  int child;
  double w;          // -sum log(y!) of the fill
  double log_mult;   // log of the number of fills it stands for
};

struct Node {
  double hi = 0.0, lo = 0.0, mass = 0.0;
  bool prepared = false;
  std::vector<Arc> arcs;          // sorted by w + hi(child) once prepared
  std::vector<double> s_prefix;   // log-sum of w + log_mult + mass(child)
  std::vector<double> s_key;      // w + hi(child), ascending
};

struct Class { double q; double log_count; };

double log_add(double a, double b) {
  if (a == -INFINITY) return b;
  if (b == -INFINITY) return a;
  if (a < b) std::swap(a, b);
  return a + std::log1p(std::exp(b - a));
}

class FastNetwork {
 public:
  FastNetwork(const std::vector<int>& rows, const std::vector<int>& cols,
              double log_p_obs)
      : rows_(rows), cols_(cols), m_((int)rows.size()),
        seen_(cols.size()), layer_(cols.size()) {
    int n = 0;
    for (int v : rows_) n += v;
    lf_.assign(n + 2, 0.0);
    for (int v = 1; v <= n + 1; ++v) lf_[v] = lf_[v - 1] + std::log((double)v);
    log_k_ = -lf_[n];
    for (int v : rows_) log_k_ += lf_[v];
    for (int v : cols_) log_k_ += lf_[v];
    log_thresh_ = log_p_obs + std::log1p(TIE_TOL);
    // Change A: bits per row residual.
    int maxr = *std::max_element(rows_.begin(), rows_.end());
    bits_ = 1;
    while ((1 << bits_) <= maxr) ++bits_;
    fits_ = bits_ * m_ <= 64;
  }

  // Builds the whole state graph. Throws OverBudget once more than
  // `budget` transitions have been stored (used to compare the two
  // orientations cheaply).
  struct OverBudget {};
  void build_graph(size_t budget = SIZE_MAX) {
    if (!fits_) {
      if (budget == SIZE_MAX)
        Rcpp::stop("table too large for 64-bit state keys");
      throw OverBudget();
    }
    budget_ = budget;
    std::vector<int> start = rows_;
    std::sort(start.begin(), start.end());
    root_ = build(0, start);
  }
  size_t arcs_built() const { return arcs_built_; }

  double p_value() {
    const int root = root_;
    const int c = (int)cols_.size();
    std::vector<std::vector<Class>> classes(nodes_.size());
    classes[root].push_back({0.0, 0.0});
    double p = 0.0;

    for (int col = 0; col < c - 1; ++col) {
      for (int id : layer_[col]) {
        std::vector<Class>& cl = classes[id];
        if (cl.empty()) continue;
        merge_classes(cl);
        std::vector<double> cum(cl.size() + 1, -INFINITY);
        for (size_t k = 0; k < cl.size(); ++k)
          cum[k + 1] = log_add(cum[k], cl[k].log_count + cl[k].q);
        Node& nd = nodes_[id];
        prepare(nd);
        const double room = log_thresh_ - log_k_;
        // Change C: transitions with w + hi <= room - q_max put every
        // class in S; they form a prefix of nd.arcs.
        const size_t all_s = std::upper_bound(nd.s_key.begin(),
            nd.s_key.end(), room - cl.back().q) - nd.s_key.begin();
        if (all_s > 0)
          p += std::exp(cum.back() + log_k_ + nd.s_prefix[all_s]);
        const double q_min = cl.front().q;
        for (size_t a = all_s; a < nd.arcs.size(); ++a) {
          const Arc& arc = nd.arcs[a];
          const Node& ch = nodes_[arc.child];
          // Every class is outside S: nothing to add or carry.
          if (q_min + arc.w + ch.lo > room) continue;
          const size_t s_end = upper_q(cl, room - arc.w - ch.hi);
          const size_t u_beg = upper_q(cl, room - arc.w - ch.lo);
          if (s_end > 0)
            p += std::exp(cum[s_end] + log_k_ + arc.w + arc.log_mult +
                          ch.mass);
          std::vector<Class>& dst = classes[arc.child];
          for (size_t k = s_end; k < u_beg; ++k)
            dst.push_back({cl[k].q + arc.w, cl[k].log_count + arc.log_mult});
        }
        std::vector<Class>().swap(cl);
      }
    }
    return std::min(p, 1.0);
  }

  size_t n_nodes() const { return nodes_.size(); }
  size_t n_arcs() const {
    size_t s = 0;
    for (const Node& nd : nodes_) s += nd.arcs.size();
    return s;
  }

 private:
  std::vector<int> rows_, cols_;
  int m_, bits_;
  bool fits_;
  std::vector<double> lf_;
  double log_k_, log_thresh_;
  std::vector<Node> nodes_;
  std::vector<std::unordered_map<uint64_t, int>> seen_;
  std::vector<std::vector<int>> layer_;
  int root_ = 0;
  size_t budget_ = SIZE_MAX, arcs_built_ = 0;

  uint64_t key(const std::vector<int>& s) const {
    uint64_t k = 0;
    for (int v : s) k = (k << bits_) | (uint64_t)v;
    return k;
  }

  int build(int col, const std::vector<int>& state) {
    const uint64_t k = key(state);
    auto it = seen_[col].find(k);
    if (it != seen_[col].end()) return it->second;
    const int id = (int)nodes_.size();
    nodes_.emplace_back();
    seen_[col][k] = id;
    layer_[col].push_back(id);

    int total = 0;
    double mass = 0.0;
    for (int r : state) { total += r; mass -= lf_[r]; }
    for (size_t j = col; j < cols_.size(); ++j) mass -= lf_[cols_[j]];
    nodes_[id].mass = mass + lf_[total];

    if (col == (int)cols_.size() - 1) {
      double v = 0.0;
      for (int r : state) v -= lf_[r];
      nodes_[id].hi = nodes_[id].lo = v;
      return id;
    }

    // Change B: enumerate fills up to symmetry among equal rows.
    std::vector<Arc> arcs;
    std::vector<int> y(m_, 0), child(m_);
    std::vector<int> suffix(m_ + 1, 0);
    for (int i = m_ - 1; i >= 0; --i) suffix[i] = suffix[i + 1] + state[i];
    fill(0, cols_[col], 0.0, state, suffix, y, child, col, arcs);

    // Merge transitions with the same child and weight. Without tied
    // rows this almost never applies, so it is skipped there.
    bool tied = false;
    for (int i = 1; i < m_; ++i) tied = tied || state[i] == state[i - 1];
    if (tied) merge_arcs(arcs);
    arcs_built_ += arcs.size();
    if (arcs_built_ > budget_) throw OverBudget();

    double hi = -INFINITY, lo = INFINITY;
    for (const Arc& a : arcs) {
      hi = std::max(hi, a.w + nodes_[a.child].hi);
      lo = std::min(lo, a.w + nodes_[a.child].lo);
    }
    Node& nd = nodes_[id];   // safe: no more nodes are added below
    nd.hi = hi;
    nd.lo = lo;
    nd.arcs = std::move(arcs);
    return id;
  }

  // Change C, done lazily: sort a state's transitions by w + hi(child)
  // and form the prefix sums, only when the forward pass reaches the
  // state. Many states are built for their extremes but never reached.
  void prepare(Node& nd) {
    if (nd.prepared) return;
    nd.prepared = true;
    std::sort(nd.arcs.begin(), nd.arcs.end(),
              [&](const Arc& a, const Arc& b) {
      return a.w + nodes_[a.child].hi < b.w + nodes_[b.child].hi;
    });
    nd.s_key.resize(nd.arcs.size());
    nd.s_prefix.assign(nd.arcs.size() + 1, -INFINITY);
    for (size_t a = 0; a < nd.arcs.size(); ++a) {
      const Node& ch = nodes_[nd.arcs[a].child];
      nd.s_key[a] = nd.arcs[a].w + ch.hi;
      nd.s_prefix[a + 1] = log_add(nd.s_prefix[a],
          nd.arcs[a].w + nd.arcs[a].log_mult + ch.mass);
    }
  }

  static void merge_arcs(std::vector<Arc>& arcs) {
    std::sort(arcs.begin(), arcs.end(), [](const Arc& a, const Arc& b) {
      return a.child != b.child ? a.child < b.child : a.w < b.w;
    });
    size_t out = 0;
    for (size_t i = 0; i < arcs.size(); ++i) {
      if (out > 0 && arcs[i].child == arcs[out - 1].child &&
          arcs[i].w - arcs[out - 1].w < MERGE_TOL) {
        arcs[out - 1].log_mult = log_add(arcs[out - 1].log_mult,
                                         arcs[i].log_mult);
      } else {
        arcs[out++] = arcs[i];
      }
    }
    arcs.resize(out);
  }

  // Fills rows i.. of the current column. Within a run of rows with
  // equal residual totals, values are non-increasing, so each
  // multiset of values is generated once.
  void fill(int i, int left, double w, const std::vector<int>& state,
            const std::vector<int>& suffix, std::vector<int>& y,
            std::vector<int>& child, int col, std::vector<Arc>& arcs) {
    if (i == m_) {
      if (left != 0) return;
      // child is this build's own buffer: the recursive build only
      // reads it, and it is rewritten for the next fill.
      for (int r = 0; r < m_; ++r) child[r] = state[r] - y[r];
      std::sort(child.begin(), child.end());
      const int cid = build(col + 1, child);
      arcs.push_back({cid, w, log_multiplicity(state, y)});
      return;
    }
    const bool same_group = i > 0 && state[i] == state[i - 1];
    const int lo = std::max(0, left - suffix[i + 1]);
    int hi = std::min(state[i], left);
    if (same_group) hi = std::min(hi, y[i - 1]);
    for (int v = lo; v <= hi; ++v) {
      y[i] = v;
      fill(i + 1, left - v, w - lf_[v], state, suffix, y, child, col, arcs);
    }
    y[i] = 0;
  }

  // log( prod over groups of g! / prod over runs of run! ).
  double log_multiplicity(const std::vector<int>& state,
                          const std::vector<int>& y) const {
    double v = 0.0;
    int g = 1, run = 1;
    for (int i = 1; i <= m_; ++i) {
      const bool same_group = i < m_ && state[i] == state[i - 1];
      if (same_group && y[i] == y[i - 1]) {
        ++run;
      } else {
        v -= lf_[run];
        run = 1;
      }
      if (same_group) {
        ++g;
      } else {
        v += lf_[g];
        g = 1;
      }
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

// orient: 0 (the default) puts the shorter margin in the rows, 1 the
// longer, and 2 chooses. Ties in the row margin create symmetry that
// change B exploits, so the better orientation depends on the
// margins, not only on the shape. The automatic rule builds the
// graph with the shorter margin as rows, then tries the other
// orientation with a budget of half as many transitions, and keeps
// it only if it fits. Measured, the trial build costs more than it
// saves, so it is not the default. stats prints the graph size.
// [[Rcpp::export(name = ".rxc_net_fast_cpp")]]
double rxc_net_fast_cpp(IntegerMatrix dat, int orient = 0,
                        bool stats = false) {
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

  // Orientation with the shorter margin as rows, and the other one.
  std::vector<int> r_short = rows, c_short = cols;
  if (r_short.size() > c_short.size()) std::swap(r_short, c_short);
  std::vector<int> r_long = c_short, c_long = r_short;
  std::sort(c_short.begin(), c_short.end());
  std::sort(c_long.begin(), c_long.end());

  FastNetwork a(orient == 1 ? r_long : r_short,
                orient == 1 ? c_long : c_short, log_p_obs);
  a.build_graph();
  FastNetwork* use = &a;
  FastNetwork b(r_long, c_long, log_p_obs);
  if (orient == 2) {
    try {
      b.build_graph(a.arcs_built() / 2);
      use = &b;
    } catch (const FastNetwork::OverBudget&) {
      // keep the default orientation
    }
  }
  const double p = use->p_value();
  if (stats)
    Rcpp::Rcout << "nodes " << use->n_nodes() << " arcs " << use->n_arcs()
                << " switched " << (use == &b) << "\n";
  return p;
}

// t2x_cand_count.cpp
// Counting copy of t2x_cand.cpp (generated inline by the study): the
// same kernel returning the p-value with four work counters.
//
// t2x_cand.cpp
// Recommended variant of the tree speedup study (2026-11-24;
// docs/rxc_tree_dp_speedup_study_2026-11-24.md). It is
// src/rxc_tree_dp.cpp with the changes below; the tree, the upper
// bounds and the order of the tests are unchanged. Built by
// t2x_mk_cand.py from t2x_three.cpp, which stacks t2x_fix, t2x_nobulk,
// t2x_band and the three-row case.
//
//   A. Per-call fixed cost: rng = false; the table of log factorials
//      is built first (compensated sum) and the constants are read
//      from it, so no lgamma is called; the reordered table goes to
//      a std::vector, not a new R matrix; the per-depth caps are one
//      flat array; the last-column scratch table is allocated only
//      when the memo cannot be used.
//   B. The lower-bound (BULK) test above the last free column is
//      removed, with concentration_lp and the all-row caps. It
//      decided 12 of 6.6e8 children over 517 tables. A subtree wholly
//      in U is still found by the exact minimum of its last-column
//      problems. The residual of the last row is computed only when
//      the U2 bound is first needed at a node.
//   C. The backward pass of the last free column fills only the
//      budgets a search can reach, and its tables are not zero-filled.
//   D. With three rows the last free column uses no tables: after the
//      first row the other two form a 2 x 2 problem, whose maximum is
//      at the hypergeometric mode and whose minimum is at an end of
//      the range (last_three).
//
// Header of src/rxc_tree_dp.cpp:
//
// rxc_tree_dp.cpp
// Second-generation m x c tree kernel (code label tree-rxc-dp).
//
// Same tree, bounds and certificates as rxc_tree_memo.cpp (tree-rxc),
// which stays frozen as the routine described in paper 02. Six
// changes, measured in docs/rxc_tree_improvement_plan_2026-11-22.md:
//
//   1. No call is made for a complete table. At the last free cell
//      the prefix mass equals the table probability, so a child that
//      passes the prefix-mass test lies in U and contributes nothing.
//   2. Per-column constants (the later columns' total and balanced
//      splits) are computed once on entering a column, not at every
//      node.
//   3. The last free column is solved as an m x 2 problem on the
//      residual rows (subtree reduction). One backward pass gives the
//      exact largest and smallest completion log-probability for
//      every (row, budget); a depth-first search with those exact
//      bounds replaces the generic recursion, and a subtree in S adds
//      its mass in closed form by Vandermonde's convolution. The
//      tables are cached by the residual-row vector. Only bounds are
//      cached; partial tables are never merged, so the routine stays
//      tree-based.
//   4. The table is put in a fixed orientation and order before the
//      traversal (canonical_order below).
//   5. Above the last free column, a child that water-filling fails
//      to skip is also tested against the two-column reduction bound
//      U2 (results-synthesis whitepaper, Proposition 7.2).
//   6. In the last free column the residual rows are sorted, and
//      tied rows are enumerated once per pair with a multiplicity
//      (last_dfs below).
//
// Change 3 is skipped when m = 2: the last free column then holds a
// single cell, and the backward pass costs more than it saves.
//
// Notation: m rows, c columns, n grand total, row margins r_i,
// column margins c_j, path index t over the (m-1)(c-1) free cells in
// column order. The p-value is accumulated directly as the mass of
// S = {Pr(Y) <= Pr_obs * (1 + tol)}, tol = 3.45254e-7 as in
// fisher.test.

#include <Rcpp.h>
#include <vector>
#include <algorithm>
#include <functional>
#include <cmath>
#include <cstdint>
#include <unordered_map>
#include <memory>

using namespace Rcpp;

namespace {

const double RXC_TOL = 3.45254e-7;

// Neumaier compensated sum. The p-value adds up to about 1e8
// masses of very different sizes; plain summation drifted by up to
// 2e-9 relative on 5 x 6 tables, compensated summation agrees with
// fisher.test to about 1e-13 (plan, Section 8.5).
struct KSum {
  double sum = 0.0, comp = 0.0;
  KSum& operator=(double x) { sum = x; comp = 0.0; return *this; }
  KSum& operator+=(double x) {
    const double t = sum + x;
    if (std::fabs(sum) >= std::fabs(x)) comp += (sum - t) + x;
    else comp += (x - t) + sum;
    sum = t;
    return *this;
  }
  operator double() const { return sum + comp; }
};

struct RxcState {
  int m, c, n;                       // rows, columns, grand total
  std::vector<int> rmarg, cmarg;     // observed row/column margins
  std::vector<int> rresid, cresid;   // residual row/column margins
  std::vector<int> y;                // current table, m*c ints, row-major
  double log_const;                  // log(prod r_i! prod c_j! / n!)
  double p_obs;
  double log_thresh;                 // log(p_obs * (1 + tol))
  KSum pval;                         // accumulated mass of S
  std::vector<double> lf;            // lf[v] = log(v!)
  // Per-depth caps scratch. One buffer per path position: a single
  // shared buffer would be clobbered by the recursive calls made
  // between two siblings, leaving the parent's later children
  // bounded with a descendant's caps (observed defect: p-values
  // wrong by up to 0.8 from wrongly skipped live subtrees).
  std::vector<int> caps_at;          // (tmax + 1) * m, flat
  std::vector<int> colsuffix;        // colsuffix[j] = sum_{h>=j} c_h
  std::vector<int> col_rest;
  // Last free column, solved as an m x 2 problem.
  int t_last;                        // first path position of it
  int a_last;                        // its column total
  std::vector<int> rho, rsuf;        // residual rows and suffix sums
  std::vector<char> pair2;           // row k is the second of a tied pair
  std::unordered_map<uint64_t, int> memo;
  // vmax then vmin, (m+1)(a+1) each; entries outside the reachable
  // budgets are not set.
  std::vector<std::unique_ptr<double[]>> pool;
  std::vector<double> scratch;
  const double* vmax; const double* vmin;
  double base2, thr2;
  bool memo_ok;
  std::vector<double> col_later;
  double k_nodes = 0, k_children = 0, k_desc = 0, k_lc = 0;
  // Per-depth U2 scratch: running best values and per-row counts.
  std::vector<std::vector<double>> u2F_at;
  std::vector<std::vector<int>> u2tp_at;
};

inline int yidx(const RxcState& s, int i, int j) { return i * s.c + j; }

// log C(n, k), -inf outside the valid range.
inline double lch(const RxcState& s, int n, int k) {
  if (k < 0 || n < 0 || k > n) return -INFINITY;
  return s.lf[n] - s.lf[k] - s.lf[n - k];
}


// --- Acceptance-region skip via capped water-filling -------------
//
// The m x 2 kernel prunes with exact subtree extrema, which exist
// there because two columns make log Pr separable into concave
// one-dimensional terms. That separability is unavailable for
// c >= 3: the cells of a partial table are tied by both row and
// column constraints simultaneously.
//
// What transfers is the relaxation, and for the current column it
// can respect the row residuals. Maximize
//
//   sum_t -log(y_t!)  s.t.  sum_t y_t = budget, 0 <= y_t <= cap_t,
//
// where the caps are the residuals of the rows still open in the
// current column. The objective is separable and concave with
// identical terms, so the maximum is capped water-filling:
// allocate as evenly as possible, saturating small caps (the
// greedy-exactness lemma of the c = 2 white paper, Section 2,
// applied with box constraints). Dropping the coupling of a row's
// residual across columns keeps this a valid relaxation, and it is
// never looser than the uncapped balanced split (caps of +infinity
// recover it). Later columns use the uncapped split: their budgets
// do not depend on the value placed at the current cell, so that
// part of the bound is a per-node constant, and a fully capped
// per-child bound measured 2.7x slower end to end than this
// split — the extra tightness did not pay for its cost. When the
// bound on every completion's log-probability does not exceed
// log(Pr_obs * (1 + tol)), the subtree lies in the significance
// region S and is skipped exactly.
//
// Convexity gives a sibling cutoff on top. The child bound as a
// function of the value x placed at the current cell is
// -log(x!) plus value functions of concave programs whose
// right-hand sides (the column budget and row-i cap) move linearly
// in x, hence concave in x. The children that survive the bound
// therefore form a contiguous interval, and the scan over x stops
// at the first sub-threshold child after the interval, the r x c
// analog of the m x 2 cascade. The stop is one-sided: children
// below the first survivor are still tested one at a time.
//
// No lower bound is used above the last free column (study change
// B). The subtree mass needed on the S side is the prefix mass
// (Pagano-Halvorsen), available mid-column as well.

// Max of sum -log(y_t!) over sum y_t = budget, 0 <= y_t <= caps[t],
// caps pre-sorted ascending. -infinity if the caps cannot absorb
// the budget.
double water_fill_lp(const RxcState& s, int budget,
                     const int* caps, int q) {
  if (q <= 0) return (budget == 0) ? 0.0 : -INFINITY;
  double bound = 0.0;
  int rem_budget = budget;
  for (int t = 0; t < q; ++t) {
    const int cells_left = q - t;
    const int level = rem_budget / cells_left;
    if (caps[t] <= level) {
      // Small cap saturates; redistribute the rest more thickly.
      bound -= s.lf[caps[t]];
      rem_budget -= caps[t];
    } else {
      // No remaining cap binds: balanced split of the remainder.
      const int r2 = rem_budget % cells_left;
      bound -= (double)(cells_left - r2) * s.lf[level]
             + (double)r2 * s.lf[level + 1];
      return bound;
    }
  }
  return (rem_budget == 0) ? bound : -INFINITY;
}

// Uncapped balanced split: water-filling with no binding caps.
// Used for later columns, whose budgets do not depend on the value
// placed at the current cell, so this part of the bound is a
// per-node constant.
inline double balanced_split_lp(const RxcState& s, int q, int total) {
  if (q <= 0) return (total == 0) ? 0.0 : -INFINITY;
  const int base = total / q, rem = total % q;
  return -((double)(q - rem) * s.lf[base] +
           (double)rem * s.lf[base + 1]);
}

// After path traversal completes, fill last column and last row from
// margin residuals. Returns false if any computed cell is negative.
//
// Implementation note: this function does NOT mutate s.cresid or
// s.rresid (only s.y). An earlier version decremented s.cresid[c-1]
// in place; on the infeasibility-return code path that mutation was
// not reverted and corrupted subsequent iterations. The current form
// computes the last (m-1, c-1) cell from a local sum and reads the
// last-row cells directly from s.cresid[j], which the caller has not
// yet mutated.
bool finish_table(RxcState& s) {
  const int mm1 = s.m - 1;
  const int cm1 = s.c - 1;
  // Last column for rows 0..m-2: cell value = remaining row residual.
  int sum_last_col = 0;
  for (int i = 0; i < mm1; ++i) {
    int v = s.rresid[i];
    if (v < 0) return false;
    s.y[yidx(s, i, cm1)] = v;
    sum_last_col += v;
  }
  // (m-1, c-1) cell from last-column total minus what was just placed.
  int v_corner = s.cmarg[cm1] - sum_last_col;
  if (v_corner < 0) return false;
  s.y[yidx(s, mm1, cm1)] = v_corner;
  // Last row for cols 0..c-2: cell value = remaining column residual
  // (s.cresid[j] is the residual after path traversal in cols < c-1).
  for (int j = 0; j < cm1; ++j) {
    int v = s.cresid[j];
    if (v < 0) return false;
    s.y[yidx(s, mm1, j)] = v;
  }
  return true;
}

// --- Exact last free column ---------------------------------------
// By the subtree reduction, a node at the start of the last free
// column is an m x 2 problem on the residual rows. Its completion
// log-probability is base2 + sum_i h_i(y_i), h_i(y) = log C(rho_i, y).
// One backward pass gives the exact largest and smallest suffix sums
// (the m x 2 recursion), so every test below is exact.
inline double hrow(const RxcState& s, int i, int y) {
  return s.lf[s.rho[i]] - s.lf[y] - s.lf[s.rho[i] - y];
}

void build_extremes(RxcState& s, double* vx, double* vn) {
  const int m = s.m, w = s.a_last + 1;
  vx[m * w] = vn[m * w] = 0.0;
  for (int k = m - 1; k >= 0; --k) {
    const int bhi = std::min(s.a_last, s.rsuf[k]);
    for (int b = std::max(0, s.a_last - s.rsuf[0] + s.rsuf[k]); b <= bhi;
         ++b) {
      double mx = -INFINITY, mn = INFINITY;
      const int lo = std::max(0, b - s.rsuf[k + 1]);
      const int hi = std::min(s.rho[k], b);
      for (int y = lo; y <= hi; ++y) {
        const double h = hrow(s, k, y);
        const double x1 = h + vx[(k + 1) * w + (b - y)];
        const double x2 = h + vn[(k + 1) * w + (b - y)];
        if (x1 > mx) mx = x1;
        if (x2 < mn) mn = x2;
      }
      vx[k * w + b] = mx;
      vn[k * w + b] = mn;
    }
  }
}

// Rows with equal residuals are interchangeable in the m x 2 problem:
// swapping them maps completions to completions of equal probability.
// The rows are sorted, so tied rows are adjacent, and they are taken
// in disjoint pairs (k-1, k), with pair2[k] set. Only y_k <= y_{k-1}
// is enumerated, with weight 2 when y_k < y_{k-1} (the pair's orbit
// size). Bounds stay valid (the constrained set is smaller). A skip
// into S whose pair is split by the skip, with row k placed and row
// k+1 its partner, sums the constrained completions explicitly; any
// other skip adds the closed-form Vandermonde mass, because pairs
// entirely below it contribute whole orbits.
void last_dfs(RxcState& s, int k, int b, double q, int prev, double wgt) {
  const int w = s.a_last + 1;
  const int lo = std::max(0, b - s.rsuf[k + 1]);
  int hi = std::min(s.rho[k], b);
  const bool second = s.pair2[k];
  if (second && prev < hi) hi = prev;
  for (int y = lo; y <= hi; ++y) {
    const double wy = (second && y < prev) ? 2.0 * wgt : wgt;
    const double v = q + hrow(s, k, y);
    const int b2 = b - y;
    if (v + s.vmax[(k + 1) * w + b2] <= s.thr2) {
      if (s.pair2[k + 1]) {
        const int lo2 = std::max(0, b2 - s.rsuf[k + 2]);
        const int hi2 = std::min(std::min(s.rho[k + 1], b2), y);
        double acc = 0.0;
        for (int z = lo2; z <= hi2; ++z)
          acc += (z < y ? 2.0 : 1.0) *
            std::exp(s.base2 + v + hrow(s, k + 1, z) +
                     lch(s, s.rsuf[k + 2], b2 - z));
        s.pval += wy * acc;
      } else {
        s.pval += wy * std::exp(s.base2 + v + lch(s, s.rsuf[k + 1], b2));
      }
    } else if (v + s.vmin[(k + 1) * w + b2] > s.thr2) {
      // whole subtree in U
    } else {
      last_dfs(s, k + 1, b2, v, y, wy);
    }
  }
}

// m = 3: rho, rsuf, base2 and thr2 are set. The sums associate as in
// last_dfs, so the same completions pass the threshold.
void last_three(RxcState& s) {
  const int a = s.a_last;
  const int hi0 = std::min(s.rho[0], a);
  for (int y0 = std::max(0, a - s.rsuf[1]); y0 <= hi0; ++y0) {
    const double v0 = 0.0 + hrow(s, 0, y0);
    const int b = a - y0;
    const int lo = std::max(0, b - s.rho[2]), hi = std::min(s.rho[1], b);
    // mode of the hypergeometric (b draws, rho_1 of rho_1 + rho_2)
    int ym = (int)(((int64_t)(b + 1) * (s.rho[1] + 1)) /
                   (s.rho[1] + s.rho[2] + 2));
    ym = std::min(std::max(ym, lo), hi);
    if (v0 + hrow(s, 1, ym) + hrow(s, 2, b - ym) <= s.thr2) {
      s.pval += std::exp(s.base2 + v0 + lch(s, s.rsuf[1], b));
      continue;
    }
    if (std::min(v0 + hrow(s, 1, lo) + hrow(s, 2, b - lo),
                 v0 + hrow(s, 1, hi) + hrow(s, 2, b - hi)) > s.thr2)
      continue;
    for (int y1 = lo; y1 <= hi; ++y1) {
      const double v = v0 + hrow(s, 1, y1) + hrow(s, 2, b - y1);
      if (v <= s.thr2) s.pval += std::exp(s.base2 + v);
    }
  }
}

void last_column(RxcState& s, double placed_lp, double lm, double det_lp) {
  const int m = s.m, w = s.a_last + 1;
  int frozen = 0;
  for (int j = 0; j < s.c - 2; ++j) frozen += s.cresid[j];
  double sum_lf = 0.0;
  for (int i = 0; i < m; ++i) {
    s.rho[i] = (i < m - 1) ? s.rresid[i] : s.rmarg[m - 1] - frozen;
    sum_lf += s.lf[s.rho[i]];
  }
  if (s.rho[m - 1] < 0) return;
  s.k_lc += 1;
  // The m x 2 problem is symmetric in its rows: sort them, which
  // makes tied rows adjacent and the cache key order-free. The row
  // sum is fixed, so the first m - 1 sorted values are the key.
  std::sort(s.rho.begin(), s.rho.end(), std::greater<int>());
  uint64_t key = 0;
  for (int i = 0; i < m - 1; ++i)
    key = key * (uint64_t)(s.n + 1) + (uint64_t)s.rho[i];
  for (int i = 1; i < m; ++i)
    s.pair2[i] = s.rho[i] == s.rho[i - 1] && !s.pair2[i - 1];
  s.rsuf[m] = 0;
  for (int i = m - 1; i >= 0; --i) s.rsuf[i] = s.rsuf[i + 1] + s.rho[i];
  if (m == 3) {
    s.base2 = s.log_const + placed_lp - det_lp - sum_lf;
    s.thr2 = s.log_thresh - s.base2;
    last_three(s);
    return;
  }
  const double* tab;
  if (s.memo_ok) {
    auto it = s.memo.find(key);
    if (it == s.memo.end()) {
      s.pool.emplace_back(new double[2 * (m + 1) * w]);
      build_extremes(s, s.pool.back().get(),
                     s.pool.back().get() + (m + 1) * w);
      it = s.memo.emplace(key, (int)s.pool.size() - 1).first;
    }
    tab = s.pool[it->second].get();
  } else {
    build_extremes(s, s.scratch.data(), s.scratch.data() + (m + 1) * w);
    tab = s.scratch.data();
  }
  s.vmax = tab;
  s.vmin = tab + (m + 1) * w;
  s.base2 = s.log_const + placed_lp - det_lp - sum_lf;
  s.thr2 = s.log_thresh - s.base2;
  if (s.vmax[s.a_last] <= s.thr2) { s.pval += std::exp(lm); return; }
  if (s.vmin[s.a_last] > s.thr2) return;
  last_dfs(s, 0, s.a_last, 0.0, 0, 1.0);
}

// Children are bounded before recursing, so a subtree is skipped
// without entering it, and by concavity of the child bound in x
// the surviving children form an interval: the scan breaks at the
// first sub-threshold child after a surviving one.
// lm is the log prefix mass (sum of conditional-hypergeometric
// log factors of the placed free cells; Pagano-Halvorsen);
// rem_pop is the conditional population N - v_ij, refreshed from
// the column suffix at each column boundary and reduced by the
// pre-placement row residual within a column.
// det_lp accumulates log(v!) of the determined last-row cells of
// columns the path has already closed (frozen residual leftovers).
// These cells never enter placed_lp, but every completion pays
// them, and the last-column problem needs them in its base
// log-weight.
void traverse(int t, int tmax, RxcState& s, double placed_lp,
              double lm, int rem_pop, double det_lp) {
  if (t == s.t_last) { last_column(s, placed_lp, lm, det_lp); return; }
  if (t > tmax) {
    if (!finish_table(s)) return;
    // placed_lp carries -log(x!) of every free cell, so only the
    // determined last column and last row need summing.
    double det = 0.0;
    const int mm1 = s.m - 1, cm1 = s.c - 1;
    for (int ii = 0; ii < s.m; ++ii)
      det += s.lf[s.y[yidx(s, ii, cm1)]];
    for (int jj = 0; jj < cm1; ++jj)
      det += s.lf[s.y[yidx(s, mm1, jj)]];
    const double p = std::exp(s.log_const + placed_lp - det);
    if (!(p - s.p_obs > s.p_obs * RXC_TOL)) s.pval += p;
    return;
  }
  // Path step t (1-indexed) -> cell (i, j) zero-indexed.
  const int tt = t - 1;
  const int i = tt % (s.m - 1);
  const int j = tt / (s.m - 1);

  // Lower bound: row i residual must be absorbable by remaining-cols
  // capacity (cols j+1..c-1), so x >= rresid - sum of those cresid.
  if (i == 0) {
    int sr = 0; double lt = 0.0;
    for (int jj = j + 1; jj < s.c; ++jj) {
      sr += s.cresid[jj];
      lt += balanced_split_lp(s, s.m, s.cresid[jj]);
    }
    s.col_rest[j] = sr; s.col_later[j] = lt;
  }
  const int sum_rest_cols = s.col_rest[j];
  s.k_nodes += 1;
  const int x_lo = std::max(0, s.rresid[i] - sum_rest_cols);
  const int x_up = std::min(s.rresid[i], s.cresid[j]);

  // Per-node constants of the child bounds. Skip side: the later
  // columns' uncapped balanced splits (budgets do not involve x)
  // and the current column's caps (rows i+1..m-1; row i excluded,
  // so caps do not involve x either), sorted ascending.
  // Prefix-mass side: the conditional-hypergeometric
  // population is rem_pop, refreshed from the column suffix at
  // each column boundary.
  if (i == 0) rem_pop = s.colsuffix[j];
  const double later = s.col_later[j];
  int* caps = &s.caps_at[(size_t)t * s.m];
  const int q_cur = s.m - 1 - i;
  for (int ii = i + 1; ii < s.m; ++ii) caps[ii - i - 1] = s.rresid[ii];
  std::sort(caps, caps + q_cur);
  const double node_const = s.log_const + placed_lp - det_lp + later;
  const double lm_base = lm - lch(s, rem_pop, s.rresid[i]);

  // U2 (two-column reduction, whitepaper Proposition 7.2), used only
  // when water-filling fails to skip a child. The later columns are
  // merged: each row's later cells are bounded by the balanced split
  // of what it leaves, and the current column keeps its total, so
  // the open rows are allocated exactly by a greedy merge of their
  // concave increments. F[K] is that allocation's value above zero
  // for K units over rows i+1..m-1; the child with value x reads
  // F[cresid[j] - x]. Children are scanned in increasing x, so the
  // first request has the largest K. The last row is never placed,
  // so its residual is recovered from the column totals: an
  // overstated residual would make U2 invalid.
  const int nl = s.c - 1 - j;
  int rlast = 0;
  std::vector<double>& F = s.u2F_at[t];
  std::vector<int>& tp = s.u2tp_at[t];
  double u2_const = 0.0;
  int u2_built = -1;
  auto rres = [&](int a) { return (a == s.m - 1) ? rlast : s.rresid[a]; };
  auto u2_extend = [&](int kneed) {
    if (u2_built < 0) {
      for (int jj = j; jj < s.c; ++jj) rlast += s.cresid[jj];
      for (int a = 0; a < s.m - 1; ++a) rlast -= s.rresid[a];
      double other = 0.0;
      for (int a = 0; a < s.m; ++a)
        if (a != i) other += balanced_split_lp(s, nl, rres(a));
      u2_const = s.log_const + placed_lp - det_lp + other;
      F.assign(1, 0.0);
      tp.assign(s.m, 1);
      u2_built = 0;
    }
    while (u2_built < kneed) {
      double best = -INFINITY;
      int ba = -1;
      for (int a = i + 1; a < s.m; ++a) {
        const int ta = tp[a], ra = rres(a);
        if (ta > ra) continue;
        const double inc = -(s.lf[ta] - s.lf[ta - 1]) +
          balanced_split_lp(s, nl, ra - ta) -
          balanced_split_lp(s, nl, ra - ta + 1);
        if (inc > best) { best = inc; ba = a; }
      }
      F.push_back(ba < 0 ? -INFINITY : F.back() + best);
      if (ba >= 0) ++tp[ba];
      ++u2_built;
    }
  };

  bool seen_live = false;
  for (int x = x_lo; x <= x_up; ++x) {
    // Prefix mass of the child: one conditional hypergeometric
    // factor (Pagano-Halvorsen). Simultaneously the subtree's
    // exact total probability and an upper bound on every
    // completion.
    const double lm_child = lm_base + lch(s, s.cresid[j], x) +
      lch(s, rem_pop - s.cresid[j], s.rresid[i] - x);

    // SKIP, free certificate: even the prefix mass cannot clear
    // the threshold, so no completion can.
    s.k_children += 1;
    if (lm_child <= s.log_thresh) {
      s.pval += std::exp(lm_child);
      continue;
    }
    // Last free cell: the prefix mass is the table probability,
    // so a child that passed the test above lies in U.
    if (t == tmax) continue;
    // SKIP, water-filling certificate (concave in x: two-sided
    // interval break).
    double bnd = node_const - s.lf[x] +
      water_fill_lp(s, s.cresid[j] - x, caps, q_cur);
    if (bnd > s.log_thresh) {
      u2_extend(s.cresid[j] - x);
      const double u2 = u2_const - s.lf[x] +
        balanced_split_lp(s, nl, s.rresid[i] - x) + F[s.cresid[j] - x];
      if (u2 < bnd) bnd = u2;
    }
    if (bnd <= s.log_thresh) {
      s.pval += std::exp(lm_child);
      if (seen_live) {
        // Concavity: every later child lies in S too. Their
        // masses are closed-form, so no bound is evaluated.
        for (int x2 = x + 1; x2 <= x_up; ++x2)
          s.pval += std::exp(lm_base + lch(s, s.cresid[j], x2) +
                             lch(s, rem_pop - s.cresid[j],
                                 s.rresid[i] - x2));
        break;
      }
      continue;
    }
    seen_live = true;
    s.k_desc += 1;
    s.y[yidx(s, i, j)] = x;
    s.rresid[i] -= x;
    s.cresid[j] -= x;
    // Crossing a column boundary freezes column j's leftover as
    // the determined last-row cell (m-1, j).
    const double det_child = (i == s.m - 2)
        ? det_lp + s.lf[s.cresid[j]] : det_lp;
    traverse(t + 1, tmax, s, placed_lp - s.lf[x], lm_child,
             rem_pop - s.rresid[i] - x, det_child);
    s.rresid[i] += x;
    s.cresid[j] += x;
  }
  s.y[yidx(s, i, j)] = 0;
}

}  // anonymous namespace

// --- Fixed orientation and order (plan step 4) ---------------------
// The p-value is invariant to permuting rows or columns and to
// transposing, but the tree size is not. Columns go in ascending
// order of total, so the largest column is the determined one and
// the second largest is solved exactly as the last free column.
// Rows go in descending order, so the determined last row is the
// smallest. The orientation is the one with fewer column vectors
// above the exact last free column: the sum over every column but
// the two largest of log C(c_j + m - 1, m - 1), the log count of
// ways to split c_j over m rows with the row caps ignored. Ties keep
// the table as given. Chosen among three proxies on 65 timed tables
// (docs/rxc_tree_improvement_plan_2026-11-22.md, Section 8.5).
double orient_cost(const std::vector<int>& cols, int m) {
  std::vector<int> cs = cols;
  std::sort(cs.begin(), cs.end());
  double v = 0.0;
  for (size_t k = 0; k + 2 < cs.size(); ++k)
    v += std::lgamma(cs[k] + m) - std::lgamma(cs[k] + 1.0) -
         std::lgamma((double)m);
  return v;
}

// Writes the reordered table to out (row-major) and its size to m, c.
void canonical_order(const IntegerMatrix& dat, std::vector<int>& out,
                     int& m, int& c) {
  const int m0 = dat.nrow(), c0 = dat.ncol();
  std::vector<int> rs(m0, 0), cs(c0, 0);
  for (int i = 0; i < m0; ++i)
    for (int j = 0; j < c0; ++j) {
      rs[i] += dat(i, j);
      cs[j] += dat(i, j);
    }
  const bool flip = orient_cost(rs, c0) < orient_cost(cs, m0);
  m = flip ? c0 : m0; c = flip ? m0 : c0;
  const std::vector<int>& rm = flip ? cs : rs;
  const std::vector<int>& cm = flip ? rs : cs;
  std::vector<int> ro(m), co(c);
  for (int i = 0; i < m; ++i) ro[i] = i;
  for (int j = 0; j < c; ++j) co[j] = j;
  std::stable_sort(ro.begin(), ro.end(),
                   [&](int a, int b) { return rm[a] > rm[b]; });
  std::stable_sort(co.begin(), co.end(),
                   [&](int a, int b) { return cm[a] < cm[b]; });
  out.resize((size_t)m * c);
  for (int i = 0; i < m; ++i)
    for (int j = 0; j < c; ++j)
      out[(size_t)i * c + j] = flip ? dat(co[j], ro[i]) : dat(ro[i], co[j]);
}

// [[Rcpp::export(name = "t2x_cand_count", rng = false)]]
NumericVector t2x_cand_count_cpp(IntegerMatrix dat_in) {
  if (dat_in.nrow() < 2) Rcpp::stop("dat must have at least 2 rows");
  if (dat_in.ncol() < 2) Rcpp::stop("dat must have at least 2 columns");
  for (int k = 0; k < dat_in.size(); ++k)
    if (dat_in[k] < 0) Rcpp::stop("dat entries must be non-negative");
  RxcState s;
  std::vector<int> dat;
  canonical_order(dat_in, dat, s.m, s.c);

  s.rmarg.assign(s.m, 0);
  s.cmarg.assign(s.c, 0);
  s.y.assign(s.m * s.c, 0);
  for (int i = 0; i < s.m; ++i) {
    for (int j = 0; j < s.c; ++j) {
      const int v = dat[(size_t)i * s.c + j];
      s.rmarg[i] += v;
      s.cmarg[j] += v;
    }
  }
  s.n = 0;
  for (int v : s.rmarg) s.n += v;

  // Log-factorial table, sized to the grand total (no cell exceeds
  // it), built with a compensated sum; every constant below is read
  // from it.
  s.lf.assign(s.n + 2, 0.0);
  KSum acc; acc = 0.0;
  for (int v = 1; v <= s.n + 1; ++v) {
    acc += std::log((double)v);
    s.lf[v] = acc;
  }

  s.log_const = -s.lf[s.n];
  for (int v : s.rmarg) s.log_const += s.lf[v];
  for (int v : s.cmarg) s.log_const += s.lf[v];
  double sum_log_obs = 0.0;
  for (int v : dat) sum_log_obs += s.lf[v];
  s.p_obs = std::exp(s.log_const - sum_log_obs);

  s.rresid = s.rmarg;
  s.cresid = s.cmarg;
  s.pval = 0.0;
  s.log_thresh = std::log(s.p_obs) + std::log1p(RXC_TOL);

  const int tmax = (s.m - 1) * (s.c - 1);
  s.caps_at.resize((size_t)(tmax + 1) * s.m);
  s.colsuffix.assign(s.c + 1, 0);
  for (int j = s.c - 1; j >= 0; --j)
    s.colsuffix[j] = s.colsuffix[j + 1] + s.cmarg[j];
  s.col_rest.assign(s.c, 0);
  // m = 2: one free cell per column; use the generic path (header).
  s.t_last = (s.m > 2) ? (s.m - 1) * (s.c - 2) + 1 : tmax + 2;
  s.a_last = s.cmarg[s.c - 2];
  s.rho.assign(s.m, 0); s.rsuf.assign(s.m + 1, 0);
  s.pair2.assign(s.m + 2, 0);
  s.memo_ok = (s.m - 1) * std::log2((double)s.n + 1.0) < 63.0;
  if (!s.memo_ok) s.scratch.resize(2 * (s.m + 1) * (s.a_last + 1));
  s.col_later.assign(s.c, 0.0);
  s.u2F_at.assign(tmax + 1, std::vector<double>());
  s.u2tp_at.assign(tmax + 1, std::vector<int>());

  traverse(1, tmax, s, 0.0, 0.0, s.n, 0.0);

  // Round-off can carry a sum of masses slightly past 1.
  const double p = s.pval;
  return NumericVector::create(_["p"] = p > 1.0 ? 1.0 : p,
    _["nodes"] = s.k_nodes, _["children"] = s.k_children,
    _["descents"] = s.k_desc, _["lastcol"] = s.k_lc);
}

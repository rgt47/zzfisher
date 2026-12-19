"""Scratch prototypes of tree-rxc. The package source is not touched.
  rxc_v1.cpp: (a) no recursion at the last free cell, where the prefix
              mass is the table probability; (b) per-column constants
              computed once per column entry.
  rxc_v2.cpp: v1 plus exact handling of the last free column as an
              m x 2 problem (backward-pass extremes, memoized by the
              residual rows; bounds are cached, paths are not merged)."""
import pathlib, sys
here = pathlib.Path(__file__).parent
src = pathlib.Path(sys.argv[1]).read_text()
def rep(s, old, new, n=1):
  assert s.count(old) == n, (old, s.count(old))
  return s.replace(old, new)

v1 = src
v1 = rep(v1, '  long n_bulk;                       // subtrees disposed of by BULK\n',
  '  long n_bulk;\n  std::vector<int> col_rest;\n  std::vector<double> col_later;\n')
v1 = rep(v1,
  '  int sum_rest_cols = 0;\n  for (int jj = j + 1; jj < s.c; ++jj) sum_rest_cols += s.cresid[jj];\n',
  '  if (i == 0) {\n    int sr = 0; double lt = 0.0;\n'
  '    for (int jj = j + 1; jj < s.c; ++jj) {\n      sr += s.cresid[jj];\n'
  '      lt += balanced_split_lp(s, s.m, s.cresid[jj]);\n    }\n'
  '    s.col_rest[j] = sr; s.col_later[j] = lt;\n  }\n'
  '  const int sum_rest_cols = s.col_rest[j];\n')
v1 = rep(v1,
  '  double later = 0.0;\n  for (int jj = j + 1; jj < s.c; ++jj)\n    later += balanced_split_lp(s, s.m, s.cresid[jj]);\n',
  '  const double later = s.col_later[j];\n')
v1 = rep(v1, '      ++s.n_skipped;\n      continue;\n    }\n    // SKIP, water-filling',
  '      ++s.n_skipped;\n      continue;\n    }\n'
  '    // Last free cell: the prefix mass is the table probability,\n'
  '    // so a child that passed the test above lies in U.\n'
  '    if (t == tmax) continue;\n    // SKIP, water-filling')
v1 = rep(v1, '  s.n_bulk = 0;\n', '  s.n_bulk = 0;\n  s.col_rest.assign(s.c, 0);\n  s.col_later.assign(s.c, 0.0);\n')
base = v1
v1 = rep(v1, 'name = ".rxc_tree_memo_cpp"', 'name = "rxc_v1"')
v1 = rep(v1, 'double rxc_tree_memo_cpp(', 'double rxc_v1_impl(')
(here / 'rxc_v1.cpp').write_text(v1)

v2 = base
v2 = rep(v2, '#include <cmath>\n', '#include <cmath>\n#include <cstdint>\n#include <unordered_map>\n')
v2 = rep(v2, '  std::vector<int> col_rest;\n',
  '  std::vector<int> col_rest;\n'
  '  // Last free column, solved as an m x 2 problem.\n'
  '  int t_last;                        // first path position of it\n'
  '  int a_last;                        // its column total\n'
  '  std::vector<int> rho, rsuf;        // residual rows and suffix sums\n'
  '  std::unordered_map<uint64_t, int> memo;\n'
  '  std::vector<std::vector<double>> pool;  // vmax then vmin, (m+1)(a+1) each\n'
  '  std::vector<double> scratch;\n'
  '  const double* vmax; const double* vmin;\n'
  '  double base2, thr2;\n'
  '  bool memo_ok;\n')
lastcol = r'''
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
  for (int b = 0; b < w; ++b) {
    vx[m * w + b] = (b == 0) ? 0.0 : -INFINITY;
    vn[m * w + b] = (b == 0) ? 0.0 : INFINITY;
  }
  for (int k = m - 1; k >= 0; --k) {
    for (int b = 0; b < w; ++b) {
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

void last_dfs(RxcState& s, int k, int b, double q) {
  const int w = s.a_last + 1;
  const int lo = std::max(0, b - s.rsuf[k + 1]);
  const int hi = std::min(s.rho[k], b);
  for (int y = lo; y <= hi; ++y) {
    const double v = q + hrow(s, k, y);
    const int b2 = b - y;
    if (v + s.vmax[(k + 1) * w + b2] <= s.thr2) {
      s.pval += std::exp(s.base2 + v + lch(s, s.rsuf[k + 1], b2));
    } else if (v + s.vmin[(k + 1) * w + b2] > s.thr2) {
      // whole subtree in U
    } else {
      last_dfs(s, k + 1, b2, v);
    }
  }
}

void last_column(RxcState& s, double placed_lp, double lm, double det_lp) {
  const int m = s.m, w = s.a_last + 1;
  int frozen = 0;
  for (int j = 0; j < s.c - 2; ++j) frozen += s.cresid[j];
  double sum_lf = 0.0;
  uint64_t key = 0;
  for (int i = 0; i < m; ++i) {
    s.rho[i] = (i < m - 1) ? s.rresid[i] : s.rmarg[m - 1] - frozen;
    sum_lf += s.lf[s.rho[i]];
    if (i < m - 1) key = key * (uint64_t)(s.n + 1) + (uint64_t)s.rho[i];
  }
  if (s.rho[m - 1] < 0) return;
  s.rsuf[m] = 0;
  for (int i = m - 1; i >= 0; --i) s.rsuf[i] = s.rsuf[i + 1] + s.rho[i];
  const double* tab;
  if (s.memo_ok) {
    auto it = s.memo.find(key);
    if (it == s.memo.end()) {
      s.pool.emplace_back(2 * (m + 1) * w);
      build_extremes(s, s.pool.back().data(),
                     s.pool.back().data() + (m + 1) * w);
      it = s.memo.emplace(key, (int)s.pool.size() - 1).first;
    }
    tab = s.pool[it->second].data();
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
  last_dfs(s, 0, s.a_last, 0.0);
}

// Children are bounded before recursing,'''
v2 = rep(v2, '\n// Children are bounded before recursing,', lastcol)
v2 = rep(v2, '              double lm, int rem_pop, double det_lp) {\n  if (t > tmax) {',
  '              double lm, int rem_pop, double det_lp) {\n'
  '  if (t == s.t_last) { last_column(s, placed_lp, lm, det_lp); return; }\n'
  '  if (t > tmax) {')
v2 = rep(v2, '  s.col_rest.assign(s.c, 0);\n',
  '  s.col_rest.assign(s.c, 0);\n'
  '  s.t_last = (s.m - 1) * (s.c - 2) + 1;\n'
  '  s.a_last = s.cmarg[s.c - 2];\n'
  '  s.rho.assign(s.m, 0); s.rsuf.assign(s.m + 1, 0);\n'
  '  s.scratch.assign(2 * (s.m + 1) * (s.a_last + 1), 0.0);\n'
  '  s.memo_ok = (s.m - 1) * std::log2((double)s.n + 1.0) < 63.0;\n')
v2 = rep(v2, 'name = ".rxc_tree_memo_cpp"', 'name = "rxc_v2"')
v2 = rep(v2, 'double rxc_tree_memo_cpp(', 'double rxc_v2_impl(')
(here / 'rxc_v2.cpp').write_text(v2)
print('ok')

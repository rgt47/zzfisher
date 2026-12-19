"""Builds the snapshots of the C++ review of src/rxc_tree_dp.cpp
(2026-11-24). Each snapshot is the kernel with the named changes and a
header saying what they are.
usage: python3 t2r_mk.py     (writes t2r_<name>.cpp for every name)"""
SRC = open('../../../src/rxc_tree_dp.cpp').read()

def apply(s, pairs):
    for a, b in pairs:
        assert s.count(a) == 1, (s.count(a), a[:70])
        s = s.replace(a, b)
    return s

DEAD = [
# the branch for a complete table is unreachable since change 1
('''  if (t > tmax) {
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
''', ''),
('    s.y[yidx(s, i, j)] = x;\n', ''),
('  s.y[yidx(s, i, j)] = 0;\n', ''),
('  s.y.assign(s.m * s.c, 0);\n', ''),
('  std::vector<int> y;                // current table, m*c ints, row-major\n', ''),
('inline int yidx(const RxcState& s, int i, int j) { return i * s.c + j; }\n\n', ''),
('  double p_obs;\n', ''),
]
THR = [
# threshold straight from the logs: no exp/log round trip, valid for
# observed probabilities below the smallest double
('''  s.p_obs = std::exp(s.log_const - sum_log_obs);
''', ''),
('''  s.log_thresh = std::log(s.p_obs) + std::log1p(RXC_TOL);
''', '''  s.log_thresh = s.log_const - sum_log_obs + std::log1p(RXC_TOL);
'''),
]
INTR = [
('''  std::vector<double> col_later;
''', '''  std::vector<double> col_later;
  unsigned ticks = 0;                // work units, for the interrupt check
'''),
('''void last_column(RxcState& s, double placed_lp, double lm, double det_lp) {
  const int m = s.m, w = s.a_last + 1;
''', '''void last_column(RxcState& s, double placed_lp, double lm, double det_lp) {
  if ((++s.ticks & 1023) == 0) Rcpp::checkUserInterrupt();
  const int m = s.m, w = s.a_last + 1;
'''),
]
SORT = [
('''  std::stable_sort(ro.begin(), ro.end(),
                   [&](int a, int b) { return rm[a] > rm[b]; });
  std::stable_sort(co.begin(), co.end(),
                   [&](int a, int b) { return cm[a] < cm[b]; });
''', '''  // Ties keep the given order (index as the second key), so std::sort
  // gives the order of a stable sort without its buffer.
  std::sort(ro.begin(), ro.end(), [&](int a, int b) {
    return rm[a] > rm[b] || (rm[a] == rm[b] && a < b); });
  std::sort(co.begin(), co.end(), [&](int a, int b) {
    return cm[a] < cm[b] || (cm[a] == cm[b] && a < b); });
'''),
]
HOT = [
('''void last_dfs(RxcState& s, int k, int b, double q, int prev, double wgt) {
  const int w = s.a_last + 1;
  const int lo = std::max(0, b - s.rsuf[k + 1]);
  int hi = std::min(s.rho[k], b);
  const bool second = s.pair2[k];
  if (second && prev < hi) hi = prev;
  for (int y = lo; y <= hi; ++y) {
    const double wy = (second && y < prev) ? 2.0 * wgt : wgt;
    const double v = q + hrow(s, k, y);
    const int b2 = b - y;
    if (v + s.vmax[(k + 1) * w + b2] <= s.thr2) {''',
'''void last_dfs(RxcState& s, int k, int b, double q, int prev, double wgt) {
  const int w = s.a_last + 1;
  const int lo = std::max(0, b - s.rsuf[k + 1]);
  int hi = std::min(s.rho[k], b);
  const bool second = s.pair2[k];
  if (second && prev < hi) hi = prev;
  // row constants and table rows read once per call
  const double* lf = s.lf.data();
  const int rk = s.rho[k];
  const double qk = q + lf[rk];
  const double* vx = s.vmax + (k + 1) * w + b;
  const double* vn = s.vmin + (k + 1) * w + b;
  const double thr = s.thr2;
  for (int y = lo; y <= hi; ++y) {
    const double wy = (second && y < prev) ? 2.0 * wgt : wgt;
    const double v = qk - lf[y] - lf[rk - y];
    const int b2 = b - y;
    if (v + vx[-y] <= thr) {'''),
('''    } else if (v + s.vmin[(k + 1) * w + b2] > s.thr2) {
      // whole subtree in U''', '''    } else if (v + vn[-y] > thr) {
      // whole subtree in U'''),
]
LACC = [
# each call of the last-column search sums its own masses in a plain
# double and adds that to the compensated total when it returns, so a
# plain sum never holds more terms than one row has values
('''  if (second && prev < hi) hi = prev;
  for (int y = lo; y <= hi; ++y) {
    const double wy = (second && y < prev) ? 2.0 * wgt : wgt;''',
 '''  if (second && prev < hi) hi = prev;
  double part = 0.0;   // masses added by this call; see the end
  for (int y = lo; y <= hi; ++y) {
    const double wy = (second && y < prev) ? 2.0 * wgt : wgt;'''),
('''        s.pval += wy * acc;
      } else {
        s.pval += wy * std::exp(s.base2 + v + lch(s, s.rsuf[k + 1], b2));''',
 '''        part += wy * acc;
      } else {
        part += wy * std::exp(s.base2 + v + lch(s, s.rsuf[k + 1], b2));'''),
('''      last_dfs(s, k + 1, b2, v, y, wy);
    }
  }
}''', '''      last_dfs(s, k + 1, b2, v, y, wy);
    }
  }
  // One compensated addition per call, not one per mass: the plain
  // sum above has at most rho_k + 1 positive terms.
  s.pval += part;
}'''),
('''    for (int y1 = lo; y1 <= hi; ++y1) {
      const double v = v0 + hrow(s, 1, y1) + hrow(s, 2, b - y1);
      if (v <= s.thr2) s.pval += std::exp(s.base2 + v);
    }''', '''    double part = 0.0;   // at most rho_1 + 1 terms, then one addition
    for (int y1 = lo; y1 <= hi; ++y1) {
      const double v = v0 + hrow(s, 1, y1) + hrow(s, 2, b - y1);
      if (v <= s.thr2) part += std::exp(s.base2 + v);
    }
    s.pval += part;'''),
]
LACCV = [
# the masses of one last-column visit are summed in a plain double and
# added to the compensated total once per visit
('''  double base2, thr2;
''', '''  double base2, thr2;
  double acc;                        // mass found by one last-column visit
'''),
('''        s.pval += wy * acc;
      } else {
        s.pval += wy * std::exp(s.base2 + v + lch(s, s.rsuf[k + 1], b2));''',
 '''        s.acc += wy * acc;
      } else {
        s.acc += wy * std::exp(s.base2 + v + lch(s, s.rsuf[k + 1], b2));'''),
('''      s.pval += std::exp(s.base2 + v0 + lch(s, s.rsuf[1], b));
      continue;''', '''      s.acc += std::exp(s.base2 + v0 + lch(s, s.rsuf[1], b));
      continue;'''),
('''      if (v <= s.thr2) s.pval += std::exp(s.base2 + v);''',
 '''      if (v <= s.thr2) s.acc += std::exp(s.base2 + v);'''),
('''    last_three(s);
    return;''', '''    s.acc = 0.0;
    last_three(s);
    s.pval += s.acc;
    return;'''),
('''  last_dfs(s, 0, s.a_last, 0.0, 0, 1.0);
}''', '''  s.acc = 0.0;
  last_dfs(s, 0, s.a_last, 0.0, 0, 1.0);
  s.pval += s.acc;
}'''),
]
PLAIN = [
('  KSum pval;                         // accumulated mass of S\n',
 '  double pval;                       // accumulated mass of S\n'),
]
VARIANTS = {
  'base': ('an unchanged copy of src/rxc_tree_dp.cpp (as of the review; '
           'the kernel after the\n// speedup study was folded in).', []),
  'dead': ('the unreachable branch for a complete table is removed, '
           'with finish_table,\n// the current-table array y, yidx and '
           'the member p_obs. Since change 1 of the\n// kernel no call '
           'is made with t > tmax.', DEAD + THR[:1] and DEAD),
  'thr': ('the threshold is log_const - sum log(cell!) + log1p(tol), '
          'without the\n// exp and log round trip through p_obs.', None),
  'intr': ('Rcpp::checkUserInterrupt() every 1,024 visits of the last '
           'free column.', INTR),
  'sort': ('the two stable sorts of canonical_order become std::sort '
           'with the index\n// as the second key (same order, no '
           'temporary buffer).', SORT),
  'hot': ('last_dfs reads its row constants and its two table rows '
          'once per call.', HOT),
  'plain': ('the p-value is a plain double sum (to measure what the '
            'compensated sum\n// costs and buys; not a recommendation).',
            PLAIN),
}
def cut_finish(s):
    i = s.index('// After path traversal completes, fill last column')
    j = s.index('// --- Exact last free column')
    return s[:i] + s[j:]

def make(name, pairs, note):
    s = apply(SRC, pairs)
    if name in ('dead', 'all'):
        s = cut_finish(s)
    s = s.replace('// [[Rcpp::export(name = ".rxc_tree_dp_cpp", rng = false)]]\ndouble rxc_tree_dp_cpp(',
                  '// [[Rcpp::export(name = "t2r_%s", rng = false)]]\ndouble t2r_%s_cpp(' % (name, name))
    assert ('t2r_%s' % name) in s
    hdr = ('// t2r_%s.cpp\n// C++ review of src/rxc_tree_dp.cpp (2026-11-24). '
           'Generated by t2r_mk.py.\n// Change: %s\n//\n' % (name, note))
    open('t2r_%s.cpp' % name, 'w').write(hdr + s)

# 'dead' must keep a local p_obs for the threshold; it therefore
# includes the threshold change.
DEAD_ALL = DEAD + THR
for name, (note, pairs) in VARIANTS.items():
    if name == 'dead':
        pairs = DEAD_ALL
        note += ' The threshold is then\n// taken straight from the logs (as t2r_thr).'
    if name == 'thr':
        pairs = [('''  s.p_obs = std::exp(s.log_const - sum_log_obs);
''', '''  s.p_obs = std::exp(s.log_const - sum_log_obs);   // leaf test only
'''), THR[1]]
    make(name, pairs, note)
make('lacc', LACC, 'each call of the last-column search sums its masses in a '
     'plain double\n// and adds the sum to the compensated total when '
     'it returns.')
make('laccv', LACCV, 'REJECTED: the masses of a whole last-column visit '
     'are summed in a plain\n// double. On tables oriented to two '
     'columns the visit is the whole table and the\n// accuracy of '
     'the compensated sum is lost (t2r_lacc_acc.csv).')
make('o3', [], 'none: an unchanged copy, to be built at -O3 by '
     't2r_o3_time.R.')
# with LACC applied first, the head of last_dfs has one more line
PART = '  double part = 0.0;   // masses added by this call; see the end\n'
HOT2 = [(HOT[0][0].replace('  if (second && prev < hi) hi = prev;\n',
                           '  if (second && prev < hi) hi = prev;\n' + PART),
         HOT[0][1].replace('  // row constants', PART + '  // row constants')),
        HOT[1]]
make('all', DEAD_ALL + INTR + SORT + LACC + HOT2,
     'the recommended combination: t2r_dead (with t2r_thr), t2r_intr, '
     't2r_sort,\n// t2r_hot and t2r_lacc.')

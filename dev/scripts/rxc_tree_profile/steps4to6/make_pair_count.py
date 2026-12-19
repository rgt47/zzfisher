s = open('rxc_s45.cpp').read()
s = s.replace('const double RXC_TOL = 3.45254e-7;', '''const double RXC_TOL = 3.45254e-7;
static double c_base_nodes = 0, c_base_exp = 0, c_sort_nodes = 0, c_sort_exp = 0,
  c_pair_nodes = 0, c_pair_exp = 0;''')
s = s.replace('void last_dfs(RxcState& s, int k, int b, double q) {\n',
  'void last_dfs(RxcState& s, int k, int b, double q) {\n  ++c_base_nodes;\n')
s = s.replace('      s.pval += std::exp(s.base2 + v + lch(s, s.rsuf[k + 1], b2));\n    } else if',
  '      s.pval += std::exp(s.base2 + v + lch(s, s.rsuf[k + 1], b2));\n      ++c_base_exp;\n    } else if')
cnt = r'''
// Counting-only DFS on a reordered m x 2 problem. pair: enforce
// y_k <= y_{k-1} when rows k-1, k form a tied pair (pairs are taken
// greedily left to right), and count the extra exp terms a skip at
// the first row of a pair would need under weighted accounting.
void cnt_dfs(RxcState& s, const std::vector<int>& rho, const std::vector<int>& rsuf,
             const double* vx, const double* vn, int k, int b, double q,
             int prev, const std::vector<char>& second, bool pair,
             double& nodes, double& exps) {
  nodes += 1;
  const int w = s.a_last + 1;
  const int lo = std::max(0, b - rsuf[k + 1]);
  int hi = std::min(rho[k], b);
  if (pair && second[k]) hi = std::min(hi, prev);
  for (int y = lo; y <= hi; ++y) {
    const double v = q + s.lf[rho[k]] - s.lf[y] - s.lf[rho[k] - y];
    const int b2 = b - y;
    if (v + vx[(k + 1) * w + b2] <= s.thr2) {
      if (pair && k + 1 < s.m && second[k + 1]) exps += std::min(y, rho[k + 1]) + 1;
      else exps += 1;
    } else if (v + vn[(k + 1) * w + b2] > s.thr2) {
    } else {
      cnt_dfs(s, rho, rsuf, vx, vn, k + 1, b2, v, y, second, pair, nodes, exps);
    }
  }
}
void last_column('''
s = s.replace('\nvoid last_column(', cnt, 1)
s = s.replace('  last_dfs(s, 0, s.a_last, 0.0);\n}', '''  last_dfs(s, 0, s.a_last, 0.0);
  {
    std::vector<int> rho0 = s.rho, rsuf0 = s.rsuf;
    std::vector<int> r2 = s.rho;
    std::sort(r2.begin(), r2.end(), std::greater<int>());
    s.rho = r2;
    for (int i = m - 1; i >= 0; --i) s.rsuf[i] = s.rsuf[i + 1] + s.rho[i];
    std::vector<double> buf(2 * (m + 1) * w);
    build_extremes(s, buf.data(), buf.data() + (m + 1) * w);
    std::vector<char> second(m + 1, 0);
    for (int i = 1; i < m; ++i)
      if (s.rho[i] == s.rho[i - 1] && !second[i - 1]) second[i] = 1;
    if (buf[s.a_last] > s.thr2 && buf[(m + 1) * w + s.a_last] <= s.thr2) {
      cnt_dfs(s, s.rho, s.rsuf, buf.data(), buf.data() + (m + 1) * w, 0, s.a_last, 0.0, 0, second, false, c_sort_nodes, c_sort_exp);
      cnt_dfs(s, s.rho, s.rsuf, buf.data(), buf.data() + (m + 1) * w, 0, s.a_last, 0.0, 0, second, true, c_pair_nodes, c_pair_exp);
    }
    s.rho = rho0; s.rsuf = rsuf0;
  }
}''')
s = s.replace('// [[Rcpp::export(name = ".rxc_tree_dp_cpp")]]\ndouble rxc_tree_dp_cpp(',
              '// [[Rcpp::export]]\nNumericVector pair_counts(')
s = s.replace('  traverse(1, tmax, s, 0.0, 0.0, s.n, 0.0);',
'''  c_base_nodes = c_base_exp = c_sort_nodes = c_sort_exp = c_pair_nodes = c_pair_exp = 0;
  traverse(1, tmax, s, 0.0, 0.0, s.n, 0.0);
  return NumericVector::create(_["base_nodes"] = c_base_nodes, _["base_exp"] = c_base_exp,
    _["sort_nodes"] = c_sort_nodes, _["sort_exp"] = c_sort_exp,
    _["pair_nodes"] = c_pair_nodes, _["pair_exp"] = c_pair_exp);''')
open('build/pair_counts.cpp', 'w').write(s)

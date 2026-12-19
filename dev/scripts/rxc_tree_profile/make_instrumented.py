"""Build two scratch copies of rxc_tree_memo.cpp:
  rxc_count.cpp  - outcome counters by depth, returned as a list
  rxc_plain.cpp  - unchanged kernel under another export name, for
                   sampling with debug symbols
The package source is not touched."""
import pathlib
import sys

src = pathlib.Path(sys.argv[1]).read_text()
out = pathlib.Path(__file__).parent


def rep(s, old, new, n=1):
  assert s.count(old) == n, (old, s.count(old))
  return s.replace(old, new)


plain = rep(src, 'name = ".rxc_tree_memo_cpp"', 'name = "rxc_plain"')
plain = rep(plain, 'double rxc_tree_memo_cpp(', 'double rxc_plain_impl(')
(out / 'rxc_plain.cpp').write_text(plain)

c = src
c = rep(c, '  long n_bulk;                       // subtrees disposed of by BULK\n',
  '  long n_bulk;\n'
  '  std::vector<long> d_node, d_child, d_pfx, d_wf, d_tail, d_bulk, d_desc;\n'
  '  long n_leaf, n_leaf_in;\n')
c = rep(c, '  if (t > tmax) {\n    if (!finish_table(s)) return;',
  '  if (t > tmax) {\n    ++s.n_leaf;\n    if (!finish_table(s)) return;')
c = rep(c, 'if (!(p - s.p_obs > s.p_obs * RXC_TOL)) s.pval += p;',
  'if (!(p - s.p_obs > s.p_obs * RXC_TOL)) { s.pval += p; ++s.n_leaf_in; }')
c = rep(c, '  bool seen_live = false;\n',
  '  bool seen_live = false;\n  ++s.d_node[t];\n')
c = rep(c, '    if (lm_child <= s.log_thresh) {\n      s.pval += std::exp(lm_child);\n',
  '    ++s.d_child[t];\n'
  '    if (lm_child <= s.log_thresh) {\n      ++s.d_pfx[t];\n'
  '      s.pval += std::exp(lm_child);\n')
c = rep(c, '    if (bnd <= s.log_thresh) {\n      s.pval += std::exp(lm_child);\n',
  '    if (bnd <= s.log_thresh) {\n      ++s.d_wf[t];\n'
  '      s.pval += std::exp(lm_child);\n')
c = rep(c, '        for (int x2 = x + 1; x2 <= x_up; ++x2)\n',
  '        s.d_tail[t] += x_up - x;\n'
  '        for (int x2 = x + 1; x2 <= x_up; ++x2)\n')
c = rep(c, '      ++s.n_bulk;\n', '      ++s.n_bulk; ++s.d_bulk[t];\n')
c = rep(c, '    s.y[yidx(s, i, j)] = x;\n    s.rresid[i] -= x;',
  '    ++s.d_desc[t];\n    s.y[yidx(s, i, j)] = x;\n    s.rresid[i] -= x;')
c = rep(c, 'name = ".rxc_tree_memo_cpp"', 'name = "rxc_count"')
c = rep(c, 'double rxc_tree_memo_cpp(IntegerMatrix dat) {',
  'List rxc_count_impl(IntegerMatrix dat) {')
c = rep(c, '  s.n_bulk = 0;\n',
  '  s.n_bulk = 0; s.n_leaf = 0; s.n_leaf_in = 0;\n'
  '  for (auto* v : {&s.d_node, &s.d_child, &s.d_pfx, &s.d_wf,\n'
  '                  &s.d_tail, &s.d_bulk, &s.d_desc})\n'
  '    v->assign(tmax + 2, 0);\n')
c = rep(c, '  if (s.pval > 1.0) s.pval = 1.0;\n  return s.pval;',
  '  if (s.pval > 1.0) s.pval = 1.0;\n'
  '  return List::create(_["p"] = s.pval, _["leaf"] = (double)s.n_leaf,\n'
  '    _["leaf_in"] = (double)s.n_leaf_in,\n'
  '    _["node"] = NumericVector(s.d_node.begin(), s.d_node.end()),\n'
  '    _["child"] = NumericVector(s.d_child.begin(), s.d_child.end()),\n'
  '    _["pfx"] = NumericVector(s.d_pfx.begin(), s.d_pfx.end()),\n'
  '    _["wf"] = NumericVector(s.d_wf.begin(), s.d_wf.end()),\n'
  '    _["tail"] = NumericVector(s.d_tail.begin(), s.d_tail.end()),\n'
  '    _["bulk"] = NumericVector(s.d_bulk.begin(), s.d_bulk.end()),\n'
  '    _["desc"] = NumericVector(s.d_desc.begin(), s.d_desc.end()));')
(out / 'rxc_count.cpp').write_text(c)
print('ok')

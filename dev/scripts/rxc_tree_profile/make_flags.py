"""rxc_flags.cpp: counting kernel whose traverse() returns which
regions its subtree holds (1 = S, 2 = U), so descents into subtrees
that turn out pure can be counted per depth."""
import pathlib
here = pathlib.Path(__file__).parent
c = (here / 'rxc_count.cpp').read_text()
def rep(s, old, new, n=1):
  assert s.count(old) == n, (old, s.count(old))
  return s.replace(old, new)
c = rep(c, 'void traverse(int t,', 'int traverse(int t,')
c = rep(c, 'if (!finish_table(s)) return;', 'if (!finish_table(s)) return 0;')
c = rep(c, '{ s.pval += p; ++s.n_leaf_in; }\n    return;',
  '{ s.pval += p; ++s.n_leaf_in; return 1; }\n    return 2;')
c = rep(c, '  ++s.d_node[t];\n', '  ++s.d_node[t];\n  int fl = 0;\n')
c = rep(c, '      ++s.d_pfx[t];\n', '      ++s.d_pfx[t]; fl |= 1;\n')
c = rep(c, '      ++s.d_wf[t];\n', '      ++s.d_wf[t]; fl |= 1;\n')
c = rep(c, '++s.n_bulk; ++s.d_bulk[t];\n', '++s.n_bulk; ++s.d_bulk[t]; fl |= 2;\n')
c = rep(c, '    traverse(t + 1, tmax, s, placed_lp - s.lf[x], lm_child,\n             rem_pop - s.rresid[i] - x, det_child);',
  '    { const int cf = traverse(t + 1, tmax, s, placed_lp - s.lf[x], lm_child,\n'
  '             rem_pop - s.rresid[i] - x, det_child);\n'
  '      fl |= cf; if (cf == 2) ++s.d_pureU[t]; if (cf == 1) ++s.d_pureS[t]; }')
c = rep(c, '  s.y[yidx(s, i, j)] = 0;\n}', '  s.y[yidx(s, i, j)] = 0;\n  return fl;\n}')
c = rep(c, 'd_bulk, d_desc;', 'd_bulk, d_desc, d_pureU, d_pureS;')
c = rep(c, '&s.d_tail, &s.d_bulk, &s.d_desc}', '&s.d_tail, &s.d_bulk, &s.d_desc, &s.d_pureU, &s.d_pureS}')
c = rep(c, '    _["desc"] = NumericVector(s.d_desc.begin(), s.d_desc.end()));',
  '    _["desc"] = NumericVector(s.d_desc.begin(), s.d_desc.end()),\n'
  '    _["pureU"] = NumericVector(s.d_pureU.begin(), s.d_pureU.end()),\n'
  '    _["pureS"] = NumericVector(s.d_pureS.begin(), s.d_pureS.end()));')
c = rep(c, 'name = "rxc_count"', 'name = "rxc_flags"')
c = rep(c, 'List rxc_count_impl(', 'List rxc_flags_impl(')
(here / 'rxc_flags.cpp').write_text(c)
print('ok')

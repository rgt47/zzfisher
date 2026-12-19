import re
p='b3_probe.cpp'
s=open(p).read()
def rep(a,b,n=1):
    global s
    assert s.count(a)>=1, a
    if n==1: assert s.count(a)==1, (a, s.count(a))
    s=s.replace(a,b)
rep("const IntegerMatrix& dat, bool settle, bool finish)\n      : settle_(settle), finish_(finish),",
    "const IntegerMatrix& dat, bool settle, bool finish, int drop, int frev)\n      : settle_(settle), finish_(finish), drop_(drop), frev_(frev),")
rep("    room_ = std::log1p(TIE_TOL);\n    for (int v : dat) room_ -= lf_[v];\n",
    "    room_ = std::log1p(TIE_TOL);\n    for (int v : dat) room_ -= lf_[v];\n"
    "    csort_.resize(c_);\n    for (int j = 0; j < c_; ++j) { csort_[j].assign(cols_.begin() + j, cols_.end()); std::sort(csort_[j].begin(), csort_[j].end()); }\n"
    "    leafL.assign(c_, 0); sleafL.assign(c_, 0); sgroupL.assign(c_, 0); dleafL.assign(c_, 0); dgroupL.assign(c_, 0); nodesL.assign(c_, 0); nocarryL.assign(c_, 0); transL.assign(c_, 0);\n")
rep("  const bool settle_, finish_;\n",
    "  const bool settle_, finish_;\n  const int drop_, frev_;\n  std::vector<std::vector<int>> csort_;\n  std::vector<double> leafL, sleafL, sgroupL, dleafL, dgroupL, nodesL, nocarryL, transL;\n  std::vector<double> lc_; int lc_col_ = -1; double sufdn_[MAX_ROWS + 1]; int cur_col_ = 0;\n")
rep("    n_trans += 1;\n", "    n_trans += 1; transL[ccol - 1] += 1; if (s_end == u_beg) nocarryL[ccol - 1] += 1;\n")
rep("lo_b -= concentrate(r[i], &cols_[col], k);", "lo_b -= concentrate(r[i], csort_[col].data(), k);")
# for_each_fill
rep("    tail_mass_ = lf_[suffix_[0] - cols_[col]];\n    for (int j = col + 1; j < c_; ++j) tail_mass_ -= lf_[cols_[j]];\n    fill(0, cols_[col], 0.0, 0.0, 0.0, state, cl, f);",
    "    tail_mass_ = lf_[suffix_[0] - cols_[col]];\n    for (int j = col + 1; j < c_; ++j) tail_mass_ -= lf_[cols_[j]];\n"
    "    cur_col_ = col;\n"
    "    if (drop_) {\n"
    "      if (lc_col_ != col) { lc_.resize(rows_.back() + 1); for (size_t v = 0; v < lc_.size(); ++v) lc_[v] = concentrate((int)v, csort_[col + 1].data(), k - 1); lc_col_ = col; }\n"
    "      sufdn_[m_] = 0.0;\n"
    "      for (int i = m_ - 1; i >= 0; --i) sufdn_[i] = sufdn_[i + 1] + concentrate(state[i], csort_[col].data(), k);\n"
    "    }\n"
    "    fill(0, cols_[col], 0.0, 0.0, 0.0, 0.0, state, cl, f);")
rep("  void fill(int i, int left, double w, double up, double lfs,\n            const int* state",
    "  void fill(int i, int left, double w, double up, double lfs, double dn,\n            const int* state")
rep("    if (i == m_) {\n      if (left == 0) {\n        const double mult = multiplicity(state, m_);\n        n_leaf += 1;\n",
    "    nodesL[cur_col_] += 1;\n    if (i == m_) {\n      if (left == 0) {\n        leafL[cur_col_] += 1;\n"
    "        if (drop_ && cl.front().q > room_ - (w - dn)) { dleafL[cur_col_] += 1; return; }\n"
    "        const double mult = multiplicity(state, m_);\n        n_leaf += 1;\n")
rep("          n_settle_leaf += 1;\n", "          n_settle_leaf += 1; sleafL[cur_col_] += 1;\n")
rep("      n_settle_group += 1;\n", "      n_settle_group += 1; sgroupL[cur_col_] += 1;\n")
rep("    const int lo = std::max(0, left - suffix_[i + 1]);\n    int hi = std::min(state[i], left);\n    if (i > 0 && state[i] == state[i - 1]) hi = std::min(hi, y_[i - 1]);",
    "    if (drop_ && cl.front().q > room_ - (w - dn - sufdn_[i])) { dgroupL[cur_col_] += 1; return; }\n"
    "    const int lo = std::max(0, left - suffix_[i + 1]);\n    int hi = std::min(state[i], left);\n    if (i > 0 && state[i] == state[i - 1]) hi = std::min(hi, y_[i - 1]);")
rep("      fill(i + 1, left - v, w - lf_[v], up + es_[state[i] - v],\n           lfs + lf_[state[i] - v], state, cl, f);",
    "      fill(i + 1, left - v, w - lf_[v], up + es_[state[i] - v],\n           lfs + lf_[state[i] - v], drop_ ? dn + lc_[state[i] - v] : 0.0, state, cl, f);")
rep("  void two_column_finish(const int* r, int a, const std::vector<Class>& cl) {\n    const int w = a + 1;",
    "  void two_column_finish(const int* r, int a, const std::vector<Class>& cl) {\n    int rr[MAX_ROWS];\n    if (frev_) { for (int i = 0; i < m_; ++i) rr[i] = r[m_ - 1 - i]; r = rr; }\n    const int w = a + 1;")
# export
rep("List nettree_count(IntegerMatrix dat, bool settle = true,\n                   bool finish = true) {",
    "List b3_probe(IntegerMatrix dat, bool settle = true,\n                   bool finish = true, int drop = 0, int frev = 0, IntegerVector perm = IntegerVector(0)) {")
rep("  BoundNetwork2 net(rows, cols, dat, settle, finish);\n  const double p = net.p_value();\n  double built = 0;",
    "  if (perm.size() == (int)cols.size()) { std::vector<int> c2(cols.size()); for (size_t j = 0; j < cols.size(); ++j) c2[j] = cols[perm[j]]; cols = c2; }\n"
    "  BoundNetwork2 net(rows, cols, dat, settle, finish, drop, frev);\n  const double p = net.p_value();\n  double built = 0;")
rep('    _["dfs_drop"] = net.n_dfs_drop, _["dfs_leafrows"] = net.n_dfs_leafrows);',
    '    _["dfs_drop"] = net.n_dfs_drop, _["dfs_leafrows"] = net.n_dfs_leafrows,\n'
    '    _["layers"] = DataFrame::create(_["built"] = net.built_, _["reached"] = net.reached_, _["classes"] = net.classes_, _["carried"] = net.carried_,\n'
    '      _["nodes"] = net.nodesL, _["leaf"] = net.leafL, _["sleaf"] = net.sleafL, _["sgroup"] = net.sgroupL, _["dleaf"] = net.dleafL, _["dgroup"] = net.dgroupL, _["trans"] = net.transL, _["nocarry"] = net.nocarryL));')
# drop the unused second export
i=s.index("SEXP nettree_switch_unused")
s=s[:i]
open(p,'w').write(s)

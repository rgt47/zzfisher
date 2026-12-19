p='b3_probe.cpp'
s=open(p).read()
def rep(a,b):
    global s
    assert s.count(a)==1, (a, s.count(a))
    s=s.replace(a,b)
rep("  const int drop_, frev_;\n", "  const int drop_, frev_;\n  double v3 = 0, u3 = 0, c3 = 0, b3 = 0, d3 = 0; bool in3_ = false; std::vector<char> seen3_;\n")
rep("    finish_dfs(r, 0, a, 0.0, cl);\n  }", "    seen3_.assign(w, 0);\n    finish_dfs(r, 0, a, 0.0, cl);\n  }")
rep("    n_dfs += 1;\n", "    n_dfs += 1; if (in3_) c3 += 1;\n")
rep("      n_dfs_leafrows += yhi - ylo + 1;\n", "      n_dfs_leafrows += yhi - ylo + 1; if (in3_) c3 += yhi - ylo + 1;\n")
rep("    for (int y = ylo; y <= yhi; ++y)\n      finish_dfs(r, k + 1, b - y, past - lf_[y] - lf_[r[k] - y], cl);",
    "    const bool top3 = (k == m_ - 3);\n"
    "    if (top3) { v3 += 1; u3 += (double)(u - s); in3_ = true;\n"
    "      if (!seen3_[b]) { seen3_[b] = 1; d3 += 1; for (int y = ylo; y <= yhi; ++y) { const int bb = b - y; b3 += std::min(r[k + 1], bb) - std::max(0, bb - suffix_[k + 2]) + 1; } } }\n"
    "    for (int y = ylo; y <= yhi; ++y)\n      finish_dfs(r, k + 1, b - y, past - lf_[y] - lf_[r[k] - y], cl);\n"
    "    if (top3) in3_ = false;")
rep('_["nodes"] = net.nodesL, _["leaf"] = net.leafL,', '_["nodes"] = net.nodesL, _["v3"] = net.v3, _["u3"] = net.u3, _["c3"] = net.c3, _["b3"] = net.b3, _["d3"] = net.d3, _["leaf"] = net.leafL,')
open(p,'w').write(s)

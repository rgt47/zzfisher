p='b3_probe.cpp'
s=open(p).read()
def rep(a,b):
    global s
    assert s.count(a)==1, (a, s.count(a))
    s=s.replace(a,b)
rep("    seen3_.assign(w, 0);\n    finish_dfs(r, 0, a, 0.0, cl);\n  }",
    "    seen3_.assign(w, 0);\n    const double before = n_dfs + n_dfs_leafrows;\n    finish_dfs(r, 0, a, 0.0, cl);\n"
    "    bool tied = false; for (int i = 0; i + 1 < m_; ++i) if (r[i] > 0 && r[i] == r[i + 1]) tied = true;\n"
    "    if (tied) tiedv += n_dfs + n_dfs_leafrows - before;\n  }")
rep("  double v3 = 0,", "  double tiedv = 0; double v3 = 0,")
rep('_["v3"] = net.v3,', '_["tiedv"] = net.tiedv, _["v3"] = net.v3,')
open(p,'w').write(s)

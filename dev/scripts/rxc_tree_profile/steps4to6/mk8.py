s = open('rxc_s7.cpp').read()
a = s.index('// Rows with equal residuals are interchangeable in the m x 2 problem:')
b = s.index('void last_column(')
new = open('s8_block.cpp').read()
s = s[:a] + new + s[b:]
s = s.replace("""  for (int i = 1; i < m; ++i)
    s.pair2[i] = s.rho[i] == s.rho[i - 1] && !s.pair2[i - 1];""", """  s.gstart[0] = 0;
  for (int i = 1; i < m; ++i) {
    s.same[i] = s.rho[i] == s.rho[i - 1];
    s.gstart[i] = s.same[i] ? s.gstart[i - 1] : i;
  }""")
s = s.replace('  last_dfs(s, 0, s.a_last, 0.0, 0, 1.0);', '  last_dfs(s, 0, s.a_last, 0.0, 0, 0, 1.0);')
s = s.replace("  std::vector<char> pair2;           // row k is the second of a tied pair\n",
              "  std::vector<char> same;            // row k ties row k - 1 (sorted)\n  std::vector<int> gstart;           // first row of the tie block of row k\n")
s = s.replace('  s.pair2.assign(s.m + 2, 0);', '  s.same.assign(s.m + 2, 0);\n  s.gstart.assign(s.m + 2, 0);')
assert 'pair2' not in s, [l for l in s.splitlines() if 'pair2' in l]
open('rxc_s8.cpp', 'w').write(s)

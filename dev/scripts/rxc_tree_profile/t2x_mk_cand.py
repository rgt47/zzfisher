"""Builds t2x_cand.cpp, the recommended variant: t2x_three.cpp with a
full header, stale comments corrected and a dead counter removed. No
change of behavior relative to t2x_three.cpp."""
s = open('t2x_three.cpp').read().replace('t2x_three', 't2x_cand')
def rep(a, b, n=1):
    global s
    assert s.count(a) == n, (s.count(a), a[:60])
    s = s.replace(a, b)
body = s[s.index('#include <Rcpp.h>'):]
s = body
orig = open('../../../src/rxc_tree_dp.cpp').read()
orig_hdr = orig[:orig.index('#include <Rcpp.h>')]
hdr = '''// t2x_cand.cpp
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
//      decided 12 of 6.6e8 children over 510 tables. A subtree wholly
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
'''
rep('''// The U side (BULK) uses the concentration lower bound below at
// every node; the subtree mass needed on the S side is the prefix
// mass (Pagano-Halvorsen), available mid-column as well.
''', '''// No lower bound is used above the last free column (study change
// B). The subtree mass needed on the S side is the prefix mass
// (Pagano-Halvorsen), available mid-column as well.
''')
rep('''// them: omitting them only loosens the upper (skip) bound, but
// silently inflates the lower (bulk) bound into invalidity — the
// observed defect was p oversubtracted by 0.1.
''', '''// them, and the last-column problem needs them in its base
// log-weight.
''')
rep('''  // so caps do not involve x either), sorted ascending. Bulk
  // side: the later columns' concentration values over the shared
  // row residuals (caps only over-estimate, which relaxes
  // validly). Prefix-mass side: the conditional-hypergeometric
''', '''  // so caps do not involve x either), sorted ascending.
  // Prefix-mass side: the conditional-hypergeometric
''')
rep('  long n_skipped;                    // subtrees skipped by the bounds\n', '')
rep('      ++s.n_skipped;\n', '', 2)
rep('  s.n_skipped = 0;\n', '')
open('t2x_cand.cpp', 'w').write(hdr + orig_hdr + s)

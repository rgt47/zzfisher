"""Share of samples by function at the top of the stack, from a macOS
sample file of a noinline build of the tree kernel. Frames are grouped
by the patterns below; what matches none is listed by name."""
import re
import sys
from collections import Counter

txt = open(sys.argv[1]).read()
sec = txt.split('Sort by top of stack')[1].split('Binary Images')[0]
groups = [
  ('traverse body', r'traverse\('),
  ('u2 lambdas', r'traverse.*\$_|lambda|operator\(\)'),
  ('water_fill_lp', r'water_fill_lp'),
  ('balanced_split_lp', r'balanced_split_lp'),
  ('concentration_lp', r'concentration_lp'),
  ('lch', r'\blch\('),
  ('last_column', r'last_column'),
  ('last_dfs', r'last_dfs'),
  ('build_extremes', r'build_extremes'),
  ('hrow', r'hrow'),
  ('distribution cache', r'build_dist|enum_values|count_completions'),
  ('KSum', r'KSum'),
  ('canonical_order / orient_cost', r'canonical_order|orient_cost'),
  ('export body and wrapper', r't2x_\w+_cpp|sourceCpp_\d+|_sourceCpp'),
  ('hash map', r'unordered_map|__hash_table|__hash'),
  ('std::vector ops', r'std::__1::vector|__split_buffer|allocator'),
  ('std::sort', r'__sort|introsort|__insertion_sort|stable_sort|__stable|__inplace_merge|__buffered'),
  ('Rcpp matrix / R API', r'Rcpp::|Rf_|R_|INTEGER|getAttrib|SETCAR'),
  ('log/exp/lgamma', r'^(log|exp|log1p|log2|lgamma_r|lgamma)\b|DYLD-STUB\$\$(log|exp|log1p|log2|lgamma)'),
  ('malloc/free/new/delete', r'malloc|free|operator new|operator delete|xzm|nano|_szone'),
  ('memmove/memset', r'memmove|memset|bzero|memcpy'),
  ('R interpreter and GC', r'bcEval|RunGenCollect|libR|mach_absolute|Sys|do_|eval'),
]
c = Counter()
tot = 0
for line in sec.strip().splitlines()[1:]:
    m = re.match(r'\s*(.*?)\s+(\d+)$', line)
    if not m:
        continue
    name, n = m.group(1), int(m.group(2))
    tot += n
    for g, pat in groups:
        if re.search(pat, name):
            c[g] += n
            break
    else:
        c['other: ' + name[:50]] += n
for g, n in c.most_common(22):
    print('%5.1f%%  %s' % (100.0 * n / tot, g))

"""Share of samples by function at the top of the stack, from a macOS
sample file of a noinline build (v5x_noinl.cpp). libm and allocator
frames are attributed to their own groups."""
import re
import sys
from collections import Counter

txt = open(sys.argv[1]).read()
sec = txt.split('Sort by top of stack')[1].split('Binary Images')[0]
groups = [
  ('fill enumeration (with inlined lambda)', r'BoundNetwork2::fill<'),
  ('state_id', r'BoundNetwork2::state_id'),
  ('key table find_or_add', r'find_or_add|KeyTable'),
  ('future_bounds', r'future_bounds'),
  ('two_column_max', r'two_column_max'),
  ('concentrate', r'BoundNetwork2::concentrate'),
  ('water_fill', r'water_fill'),
  ('classify', r'BoundNetwork2::classify'),
  ('upper_q (binary search)', r'upper_q|upper_bound'),
  ('merge_run', r'merge_run'),
  ('two_column_finish (backward pass)', r'two_column_finish'),
  ('finish_dfs', r'finish_dfs'),
  ('multiplicity', r'multiplicity'),
  ('p_value body', r'p_value'),
  ('constructor', r'BoundNetwork2::BoundNetwork2|BoundNetwork2::~'),
  ('margins', r'margins'),
  ('export wrapper', r'v5x_\w+_cpp|sourceCpp_\d+_v5x|_sourceCpp'),
  ('log/exp/log1p/lgamma', r'^(log|exp|log1p|lgamma_r|lgamma)\b|DYLD-STUB\$\$(log|exp|log1p|lgamma)'),
  ('malloc/free/new/delete', r'malloc|free|operator new|operator delete|xzm|nano'),
  ('memmove/memset', r'memmove|memset|bzero'),
  ('std::sort', r'__sort|introsort|__insertion_sort'),
  ('R interpreter and GC', r'bcEval|RunGenCollect|libR|Rf_|R_|getAttrib|SETCAR|mach_absolute'),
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
        c['other'] += n
print('total samples', tot)
for g, n in c.most_common():
    print(f'{g:42s} {n:6d} {100 * n / tot:5.1f}%')

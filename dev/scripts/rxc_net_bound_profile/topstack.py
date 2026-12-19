"""Group the 'Sort by top of stack' section of a macOS sample file."""
import re
import sys
from collections import Counter

txt = open(sys.argv[1]).read()
sec = txt.split('Sort by top of stack')[1].split('Binary Images')[0]
groups = [('log/exp/log1p', r'^(log|exp|log1p|lgamma_r|DYLD-STUB\$\$(log|exp|log1p))\b'),
          ('malloc/free', r'malloc|free|operator new|operator delete|xzm'),
          ('memmove/memset', r'memmove|memset'),
          ('merge sort', r'merge_classes'),
          ('int sort (concentrate/child)', r'introsort<.*int|__sort<'),
          ('hash map', r'hash_table|state_id'),
          ('fill enumeration', r'BoundNetwork::fill'),
          ('future_bounds', r'future_bounds|water_fill|concentrate|two_column'),
          ('kernel body (inlined)', r'rxc_net_bound_cpp'),
          ('R interpreter/GC', r'bcEval|RunGenCollect|libR'),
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
print('total', tot)
for g, n in c.most_common():
    print(f'{g:32s} {n:6d} {100 * n / tot:5.1f}%')

"""Inclusive sample counts per kernel function from a macOS sample
call tree. A frame's count is added once per path (outermost
occurrence), so recursion is not double counted."""
import re
import sys

FUN = ['p_value', 'fill<', 'state_id', 'future_bounds', 'water_fill',
       'even_split', 'concentrate', 'two_column_max', 'multiplicity',
       'merge_classes']
txt = open(sys.argv[1]).read()
tree = txt.split('Call graph:')[1].split('Total number in stack')[0]
lines = tree.splitlines()
pat = re.compile(r'^([\s+!:|]*)(\d+)\s+(.*)$')
stack = []  # (depth, name)
incl = {f: 0 for f in FUN}
self_log = {f: 0 for f in FUN}
root = None
for ln in lines:
    m = pat.match(ln)
    if not m:
        continue
    depth = len(m.group(1))
    n = int(m.group(2))
    name = m.group(3)
    while stack and stack[-1][0] >= depth:
        stack.pop()
    anc = [s[1] for s in stack]
    if re.match(r'rxc_net_bound2?_cpp\(', name) and root is None:
        root = n
    for f in FUN:
        if f in name and not any(f in a for a in anc):
            incl[f] += n
    # attribute libm log/exp to the innermost kernel function
    if re.match(r'(log|exp|log1p)\s', name) or re.match(r'(log|exp|log1p)  ', name):
        for a in reversed(anc + [name]):
            hit = [f for f in FUN if f in a]
            if hit:
                self_log[hit[0]] += n
                break
    stack.append((depth, name))
print('kernel root samples:', root)
for f in FUN:
    print(f'{f:18s} inclusive {incl[f]:6d}  ({100*incl[f]/root:5.1f}%)'
          f'   libm log/exp under it {self_log[f]:5d}')

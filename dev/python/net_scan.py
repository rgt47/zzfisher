"""Fisher's exact test for an m x 2 table: exact bounds plus merging.

Rows are placed one at a time. A partial table is settled at once if all
or none of its completions count, and partial tables with the same
remaining problem and the same product are merged. All arithmetic is on
integers, so only the final division rounds. The programs in src/ are
much faster; this one is short and serves as an independent check.

    net_scan([(3, 1), (0, 6), (5, 2)])
"""
from collections import Counter
from math import comb, prod


def net_scan(x):
    """Two-sided p-value; x is a list of rows (count, count)."""
    r, m, c = [a + b for a, b in x], len(x), sum(a for a, _ in x)
    left = [sum(r[k:]) for k in range(m + 1)]
    g = [[comb(n, y) for y in range(n + 1)] for n in r]
    t = prod(g[k][x[k][0]] for k in range(m))
    t += t * 345254 // 10**12
    hi, lo = [[{} for _ in r] + [{0: 1}] for _ in range(2)]

    def child(k, a):
        return range(max(0, a - left[k + 1]), min(r[k], a) + 1)

    for k in reversed(range(m)):
        for a in range(min(c, left[k]) + 1):
            hi[k][a] = max(g[k][y] * hi[k + 1][a - y] for y in child(k, a))
            lo[k][a] = min(g[k][y] * lo[k + 1][a - y] for y in child(k, a))
    total, states = 0, {(c, 1): 1}
    for k in range(m):
        new = Counter()
        for (a, q), w in states.items():
            for y in child(k, a):
                b, v = a - y, q * g[k][y]
                if v * hi[k + 1][b] <= t:
                    total += w * v * comb(left[k + 1], b)
                elif v * lo[k + 1][b] <= t:
                    new[b, v] += w
        states = new
    return total / comb(left[0], c)

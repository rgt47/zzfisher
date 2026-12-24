"""Fisher's exact test for an r x c table in integer arithmetic."""
from collections import Counter
from functools import lru_cache
from math import comb, factorial, prod


def net_exact(x):
    """Return (numerator, denominator) of the two-sided p-value.

    x is a list of rows. Columns are filled one at a time. A state is the sorted tuple of what
    each row has left. A table's weight is prod(row!) / prod(cell!).
    """
    if len(x) > len(x[0]):
        x = list(zip(*x))
    r = tuple(sorted(sum(row) for row in x))
    cols = sorted(sum(col) for col in zip(*x))
    t = prod(factorial(sum(row)) // prod(map(factorial, row)) for row in x)
    t += t * 345254 // 10**12

    @lru_cache(None)
    def fills(s, c):
        """Counter {(next state, factor): number of fills}."""
        part = {((), 1, c): 1}
        for i, n in enumerate(s):
            rest, new = sum(s[i + 1:]), Counter()
            for (left, w, a), k in part.items():
                for y in range(max(0, a - rest), min(n, a) + 1):
                    key = tuple(sorted(left + (n - y,)))
                    new[key, w * comb(n, y), a - y] += k
            part = new
        return {(s2, w): k for (s2, w, _), k in part.items()}

    @lru_cache(None)
    def ends(j, s):
        """Largest and smallest weight of the completions of a state."""
        if j == len(cols) - 1:
            return 1, 1
        e = [(w, *ends(j + 1, s2)) for s2, w in fills(s, cols[j])]
        return max(w * h for w, h, _ in e), min(w * l for w, _, l in e)

    # total weight of the completions: multinomial coefficient
    mass = [factorial(sum(cols[j:])) // prod(map(factorial, cols[j:]))
            for j in range(len(cols) + 1)]
    total, layer = 0, {r: Counter({1: 1})}
    for j, c in enumerate(cols):
        new = {}
        for s, recs in layer.items():
            hi, lo = ends(j, s)
            keep = []
            for q, k in recs.items():
                if q * hi <= t:
                    total += q * k * mass[j]
                elif q * lo <= t:
                    keep.append((q, k))
            if keep and j < len(cols) - 1:
                for (s2, w), k2 in fills(s, c).items():
                    d = new.setdefault(s2, Counter())
                    for q, k in keep:
                        d[q * w] += k * k2
        layer = new
    return total, mass[0]

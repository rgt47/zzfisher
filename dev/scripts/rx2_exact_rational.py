"""Exact rational two-sided Fisher p-value for m x 2 tables.

Network sweep in exact integer arithmetic: partial-path numerators
are integers, exact backward extrema bound completions, and fully
significant families are summed by Vandermonde's identity. Equal
integer numerators at a state are merged (an exact operation).
The significance threshold is P(y_obs) * (1 + tol), as in R.

Usage (one table per line, 'row margins;first-column counts'):
  python3 rx2_exact_rational.py 3.45254e-7 < tables.txt
Called by verify_rx2_exact_rational.R.
"""
import sys
from fractions import Fraction
from math import comb
from decimal import Decimal, getcontext

getcontext().prec = 40


def exact_p(r, y, tol):
    m = len(r)
    n = sum(r)
    c1 = sum(y)
    obs = 1
    for ri, yi in zip(r, y):
        obs *= comb(ri, yi)
    thr = Fraction(obs) * (1 + Fraction(tol))
    suf = [0] * (m + 1)
    for k in range(m - 1, -1, -1):
        suf[k] = suf[k + 1] + r[k]
    mx = [dict() for _ in range(m + 1)]
    mn = [dict() for _ in range(m + 1)]
    mx[m] = {c1: 1}
    mn[m] = {c1: 1}
    for k in range(m - 1, -1, -1):
        for l in range(0, c1 + 1):
            best_hi = None
            best_lo = None
            for v in range(0, r[k] + 1):
                nl = l + v
                if nl in mx[k + 1]:
                    f = comb(r[k], v)
                    hi = f * mx[k + 1][nl]
                    lo = f * mn[k + 1][nl]
                    if best_hi is None or hi > best_hi:
                        best_hi = hi
                    if best_lo is None or lo < best_lo:
                        best_lo = lo
            if best_hi is not None:
                mx[k][l] = best_hi
                mn[k][l] = best_lo
    total = 0
    states = {0: {1: 1}}
    for k in range(m):
        nxt = {}
        for l, recs in states.items():
            rest = c1 - l
            for acc, cnt in recs.items():
                if acc * mx[k][l] <= thr:
                    total += cnt * acc * comb(suf[k], rest)
                    continue
                if acc * mn[k][l] > thr:
                    continue
                for v in range(0, r[k] + 1):
                    nl = l + v
                    if nl not in mx[k + 1]:
                        continue
                    a2 = acc * comb(r[k], v)
                    d = nxt.setdefault(nl, {})
                    d[a2] = d.get(a2, 0) + cnt
        states = nxt
    for l, recs in states.items():
        for acc, cnt in recs.items():
            if acc <= thr:
                total += cnt * acc
    denom = comb(n, c1)
    return Fraction(total, denom)


def main():
    tol = float(sys.argv[1])
    for line in sys.stdin:
        parts = line.split(";")
        r = [int(x) for x in parts[0].split()]
        y = [int(x) for x in parts[1].split()]
        p = exact_p(r, y, tol)
        pd = Decimal(p.numerator) / Decimal(p.denominator)
        print(f"{pd:.25e}")


main()

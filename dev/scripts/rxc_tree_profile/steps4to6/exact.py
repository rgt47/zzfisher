# Exact p-value by enumeration with rational arithmetic.
import sys
from fractions import Fraction
from math import factorial
rows = [list(map(int, l.split())) for l in open(sys.argv[1]) if l.strip()]
m, c = len(rows), len(rows[0])
r = [sum(x) for x in rows]; cs = [sum(rows[i][j] for i in range(m)) for j in range(c)]
n = sum(r)
def pf(t):
    p = 1
    for v in t: p *= factorial(v)
    return p
obs = pf([v for row in rows for v in row])
tol = Fraction(3.45254e-7)
const = Fraction(pf(r) * pf(cs), factorial(n))
tot = Fraction(0); cnt = 0
def comps(tot_, caps):
    if len(caps) == 1:
        if tot_ <= caps[0]: yield [tot_]
        return
    for v in range(min(tot_, caps[0]) + 1):
        for rest in comps(tot_ - v, caps[1:]):
            yield [v] + rest
def rec(i, caps, prod):
    global tot, cnt
    if i == m - 1:
        q = prod * pf(caps)
        cnt += 1
        # Pr <= Pr_obs (1 + tol)  <=>  obs <= q (1 + tol)
        if obs <= q * (1 + tol):
            tot += Fraction(1, q)
        return
    for row in comps(r[i], caps):
        rec(i + 1, [a - b for a, b in zip(caps, row)], prod * pf(row))
rec(0, cs, 1)
p = const * tot
print('tables', cnt)
print('exact p (25 digits):', f'{p.numerator * 10**25 // p.denominator}')

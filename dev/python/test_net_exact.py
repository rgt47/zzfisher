"""Tests for net_exact.py. Usage: python3 dev/python/test_net_exact.py"""
import random
from fractions import Fraction
from math import factorial, prod

from net_exact import net_exact
from net_scan import net_scan


def splits(n, caps):
    """All ways to put n units in cells with the given capacities."""
    if len(caps) == 1:
        if n <= caps[0]:
            yield (n,)
        return
    for v in range(min(n, caps[0]) + 1):
        for rest in splits(n - v, caps[1:]):
            yield (v,) + rest


def enumerate_all(x):
    """p-value from the definition: visit every table with the margins."""
    def weight(cells):
        return Fraction(1, prod(map(factorial, cells)))

    def visit(rows, caps, w):
        if not rows:
            yield w
            return
        for z in splits(rows[0], caps):
            left = tuple(a - b for a, b in zip(caps, z))
            yield from visit(rows[1:], left, w * weight(z))

    limit = weight([v for row in x for v in row])
    limit *= 1 + Fraction(345254, 10**12)
    w = list(visit([sum(row) for row in x],
                   tuple(sum(col) for col in zip(*x)), Fraction(1)))
    return sum(v for v in w if v <= limit) / sum(w)


def test_enumeration():
    random.seed(5)
    for _ in range(200):
        m, c = random.choice([(3, 3), (3, 4), (2, 4), (4, 3), (3, 5), (4, 4)])
        x = [[0] * c for _ in range(m)]
        for _ in range(random.randint(5, 11)):
            x[random.randrange(m)][random.randrange(c)] += 1
        assert Fraction(*net_exact(x)) == enumerate_all(x), x


def test_two_columns():
    random.seed(6)
    for _ in range(200):
        x = [(random.randint(0, 7), random.randint(1, 7))
             for _ in range(random.randint(2, 7))]
        top, bottom = net_exact(x)
        assert top / bottom == net_scan(x), x


if __name__ == "__main__":
    for test in (test_enumeration, test_two_columns):
        test()
        print(test.__name__, "ok")

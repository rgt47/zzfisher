"""Tests for net_scan.py. Usage: python3 dev/python/test_net_scan.py"""
import random
from fractions import Fraction
from itertools import product
from math import comb, prod
from pathlib import Path

from net_scan import net_scan

REFERENCE = Path(__file__).parents[2] / "inst/tinytest/exact_rx2.txt"


def enumerate_all(x):
    """p-value from the definition: visit every table with the margins."""
    r, c = [a + b for a, b in x], sum(a for a, _ in x)

    def weight(y):
        return prod(comb(n, k) for n, k in zip(r, y))

    limit = weight([a for a, _ in x]) * (1 + Fraction(345254, 10**12))
    tables = product(*[range(n + 1) for n in r])
    weights = [weight(y) for y in tables if sum(y) == c]
    return float(Fraction(sum(w for w in weights if w <= limit),
                          comb(sum(r), c)))


def test_reference():
    n = 0
    for line in REFERENCE.read_text().splitlines():
        _, p, y, r = line.split()
        x = [(int(a), int(b) - int(a))
             for a, b in zip(y.split(","), r.split(","))]
        if float(p) > 1e-290:
            assert abs(net_scan(x) / float(p) - 1) < 1e-15, line
            n += 1
    assert n == 489


def test_enumeration():
    random.seed(1)
    n = 0
    while n < 300:
        x = [(random.randint(0, 5), random.randint(0, 5))
             for _ in range(random.randint(2, 5))]
        if sum(map(sum, x)) == 0:
            continue
        p = net_scan(x)
        assert p == enumerate_all(x), x
        y = [(b, a) for a, b in x]
        random.shuffle(y)
        assert net_scan(y) == p, x
        n += 1


def test_empty_margins():
    assert net_scan([(0, 2), (0, 3)]) == 1
    assert net_scan([(2, 0), (3, 0)]) == 1
    assert net_scan([(0, 0), (4, 1), (1, 5)]) == net_scan([(4, 1), (1, 5)])


if __name__ == "__main__":
    for test in (test_reference, test_enumeration, test_empty_margins):
        test()
        print(test.__name__, "ok")

# Writes exact p-values of Fisher's test for 493 random r x c tables, by
# integer arithmetic: type, rows, columns, p-value, counts by row.
# Takes a few minutes. Usage (from the package root):
#   python3 tools/make-exact-rxc.py > inst/tinytest/exact_rxc.txt
import random
import sys

sys.path.insert(0, 'dev/python')
from net_exact import net_exact

# rows, columns, total, number of tables
PLAN = [(3, 3, 20, 60), (3, 3, 60, 30), (3, 4, 25, 60), (3, 5, 30, 40),
        (4, 4, 20, 60), (4, 4, 30, 30), (4, 5, 25, 30), (5, 5, 20, 30),
        (3, 8, 20, 20), (4, 6, 24, 15), (3, 3, 150, 5)]
LARGE = [(4, 4, 60, 25), (5, 5, 35, 20), (4, 5, 50, 15), (3, 5, 80, 15),
         (3, 4, 150, 10), (5, 6, 32, 10), (3, 10, 40, 15), (3, 3, 400, 3)]


def decimal(n, d):
    """n / d as a decimal string with about 20 digits, any exponent."""
    e = len(str(n)) - len(str(d))
    s = n * 10**(20 - e) // d if e <= 20 else n // (d * 10**(e - 20))
    return '%se%d' % (s, e - 20)


def write_tables(plan, seed):
    random.seed(seed)
    for m, c, total, wanted in plan:
        while wanted:
            kind = random.choice(['null', 'assoc', 'skew'])
            x = [[0] * c for _ in range(m)]
            for _ in range(total):
                i = random.randrange(m)
                if kind == 'skew':
                    i = min(i, random.randrange(m))
                j = random.randrange(c)
                if kind == 'assoc' and random.random() < .6:
                    j = i % c
                x[i][j] += 1
            if min(map(sum, x)) == 0 or min(map(sum, zip(*x))) == 0:
                continue
            print(kind, m, c, decimal(*net_exact(x)),
                  ','.join(str(v) for row in x for v in row))
            wanted -= 1


write_tables(PLAN, 11)
write_tables(LARGE, 12)

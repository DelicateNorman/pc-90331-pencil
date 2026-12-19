"""Exact second rank implementation, skew-pencil and scalar checks."""
from itertools import product
from random import Random
from runpy import run_path
from pathlib import Path
from contextlib import redirect_stdout
from io import StringIO


def independent(rows, p):
    # Pivot by removing a vector and clearing its last nonzero column.
    a = [[v % p for v in r] for r in rows]
    h = 0
    while a:
        z = a.pop()
        if not any(z):
            continue
        i = max(j for j, x in enumerate(z) if x)
        a = [[(z[i]*x-r[i]*y) % p for x, y in zip(r, z)] for r in a]
        h += 1
    return h


with redirect_stdout(StringIO()):
    mod = run_path(str(Path(__file__).with_name('odd.py')))
rank = mod['rank']
bad = [[1, 1], [1, 1]]
assert rank(bad) == independent(bad, 17) == 1
rng = Random(17331)
for trial in range(600):
    m = rng.randrange(1, 15)
    a = [[rng.randrange(17) for _ in range(m)] for i in range(rng.randint(1, 16))]
    a.extend([a[0][:], [2*t for t in a[-1]]])
    assert rank(a) == independent(a, 17)
print("600 rank comparisons plus repeated row")


def skew(m, p):
    a = [[rng.randrange(p) for _ in range(m)] for _ in range(m)]
    return [[a[i][j]-a[j][i] for j in range(m)] for i in range(m)]


def check(a, b, p, height):
    m = len(a)
    def ev(t):
        return [[x+t*y for x, y in zip(r, s)] for r, s in zip(a, b)]
    ranks = [independent(ev(t), p) for t in range(p)]
    assert m < p  # every nonzero minor has degree less than p
    r = max(ranks)
    g = m-r
    c = m-independent(a+b, p)
    budget = independent(b, p)-2*(g-c)
    assert sum(r-v for v in ranks) <= budget
    t = ranks.index(min(ranks))
    v = ev(t)
    h = height
    z = [[(v[i][j] if u == w else b[i][j] if u == w+1 else 0)
          for w, j in product(range(h), range(m))]
         for u, i in product(range(h), range(m))]
    assert m*h-independent(z, p) <= h*g+budget
    return (g > c, r > min(ranks))
from collections import Counter
counts = Counter()
for m, i in product(range(3, 9), range(30)):
    counts[check(skew(m, 11), skew(m, 11), 11, 3)] += 1
# Force the rare mixed case by adjoining tJ to a three by three
# alternating pencil whose radical line moves with t.
a, b = ([[0]*5 for _ in range(5)] for _ in range(2))
for mat, i, j in [(a, 0, 1), (b, 0, 2), (b, 3, 4)]:
    mat[i][j], mat[j][i] = 1, -1
assert check(a, b, 11, 4) == (True, True)
counts[True, True] += 1
assert all(t in counts for t in product((False, True), repeat=2))
print("skew pencils (moving radical, rank drop)", sorted(counts.items()))
# Verify that one must allow drop multiplicity with a nilpotent input.
J = [[0, 1], [-1, 0]]
assert check([[0, 0], [0, 0]], J, 11, 4) == (False, True)

for n, k in product((4, 8, 16, 32, 64, 128, 256), range(1, 65)):
    for r in range(k//2+1):
        u = (k-r+1)//2
        c = 3*n*k + (n-1)**2*r + (n-1)*(2*k+(n-2)*r)
        g = n**3*k + 2*(n*k-(n-1)*u)
        cap = (n-2)*g + 2*(n**3*k+c) - n**4*k
        assert cap == (2*n*n+6*n-4)*k+2*(n-1)*(2*n-3)*r-2*(n-1)*(n-2)*u
        assert cap <= (4*n*n-2*(n%3 == 2))*k
print("binary thresholds through k=64 and n=256")

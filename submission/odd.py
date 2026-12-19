"""Exact Fourier-grid and untransformed checks over GF(17)."""
from itertools import product, combinations
from collections import Counter
from random import Random

p = 17


def rank(rows):
    piv = {}
    for a in rows:
        x = [v % p for v in a]
        for j in range(len(x)):
            v = x[j]
            if v:
                if j not in piv:
                    t = pow(v, -1, p)
                    piv[j] = [t*u % p for u in x]
                    break
                x = [(u-v*w) % p for u, w in zip(x, piv[j])]
    return len(piv)


def graph(k):
    m = 5*k
    a = [[0]*m for _ in range(m)]
    rng = Random(331903)
    for i, j in combinations(range(m), 2):
        if k == 1:
            w = int((i-j) % 5 in [1, 4])
        else:
            w = rng.randrange(p) if i//k != j//k else 0
        a[i][j] = a[j][i] = w
    return a


def mds():
    # Three parity columns over GF(17), scalar slopes 1,2,3.
    # Bipartite graph after Fourier on three positions.
    return [[0, 0, 1, 1, 1], [0, 0, 1, 2, 3]] + [[1, j, 0, 0, 0] for j in [1, 2, 3]]


def verify(a, k):
    m = 5*k
    for i, j in combinations(range(5), 2):
        assert rank([[v for h, v in enumerate(row) if h//k not in (i, j)]
                     for u, row in enumerate(a) if u//k in (i, j)]) == 2*k
    assert all(a[i][j] == a[j][i] for i, j in combinations(range(m), 2))


def pencil(a, k, z):
    return [[v*(z[i//k]-z[j//k]) for j, v in enumerate(row)]
            for i, row in enumerate(a)]


def physical(a, k, n):
    # Direct rank by sparse row elimination on translated graph equations.
    dim = 5*k
    def shift(i, u):
        if i == 0:
            return u
        s = n**(i-1)
        return u+s*(1-n*((u//s) % n == n-1))
    piv = {}
    for u, i in product(range(n**4), range(dim)):
        x = {}
        for j, v in enumerate(a[i]):
            if v == 0 or i//k == j//k:
                continue
            x[dim*shift(i//k, u)+j] = v
            x[dim*shift(j//k, u)+j] = -v % p
        while x:
            col = min(x)
            v = x[col]
            if col not in piv:
                t = pow(v, -1, p)
                piv[col] = {r: (t*w) % p for r, w in x.items()}
                break
            for r, w in piv[col].items():
                x[r] = (x.get(r, 0)-v*w) % p
                if not x[r]:
                    del x[r]
    return dim*n**4-len(piv)

def test(name, k, a):
    verify(a, k)
    m = 5*k
    unit = pencil(a, k, [0]*4+[1])
    for n in [2, 4, 8]:
        roots = [x for x in range(1, p) if pow(x, n, p) == 1]
        assert len(roots) == n
        values = {}
        collisions = 0
        for tail in product(roots, repeat=4):
            z = (1,)+tail
            h = m-rank(pencil(a, k, z))
            values[z] = h
            repeat = max(Counter(z).values())
            if repeat >= 4:
                assert h == (5*k if repeat == 5 else 3*k)
                collisions += h-k
            if repeat in [2, 3]:
                assert h <= k, (z, h)
        assert collisions == (10*n-6)*k
        special = 0
        common_sum = 0
        for b, c in product(roots, repeat=2):
            if len({1, b, c}) != 3:
                continue
            count = 0
            for v in roots:
                if v in (1, b, c):
                    continue
                f = pencil(a, k, [1, b, c, v, 0])
                h = m-rank(f+unit)
                count += h
                extra = sum(values[1, b, c, v, t]-k for t in roots
                            if t not in (1, b, c, v))
                assert extra <= 2*h
                special += extra
            assert count <= k
            common_sum += count
        total = sum(values.values())
        assert total <= k*(n**4+2*n*n+4*n-2)
        if n <= 4 and k == 1:
            assert total == physical(a, k, n)
        print(name, n, "K", total, "signed extra, common", special, common_sum)


test("cycle", 1, graph(1))
test("MDS", 1, mds())
test("two factors per party", 2, graph(2))

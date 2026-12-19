"""Binary tests: physical graph rows, nilpotent translation and CSS examples."""
from itertools import combinations, permutations, product

parties = tuple(range(5))


def xor(seq):
    result = 0
    for a in seq:
        result ^= a
    return result


def rank(rows):
    piv = {}
    for x in rows:
        while x:
            i = x.bit_length()-1
            if i not in piv:
                piv[i] = x
                break
            x ^= piv[i]
    return len(piv)


def kernel(rows, m):
    piv = {}
    null = []
    for j in range(m):
        x = sum(((r >> j) & 1) << i for i, r in enumerate(rows))
        y = 1 << j
        while x:
            i = x.bit_length()-1
            if i not in piv:
                piv[i] = (x, y)
                break
            a, b = piv[i]
            x ^= a
            y ^= b
        if not x:
            null.append(y)
    return null


def forms(p, k):
    return [[xor(v for a, b in zip(s[:k], s[k:]) for u, v in [(a, b), (b, a)]
                 if u >> j & 1) for j in range(5*k)] for s in p]


def graph(a, k):
    return [[1 << j for j in range(i*k, (i+1)*k)] + a[i*k:(i+1)*k]
            for i in parties]


def profile(p, k):
    m = 5*k
    a = forms(p, k)
    assert all(xor(t) == 0 for t in zip(*a))
    assert rank(sum(p, [])) == m
    assert all(rank(p[i]+p[j]) == 4*k for i, j in combinations(parties, 2))
    z = {(i, j): kernel(p[i]+p[j], m) for i, j in permutations(parties, 2)}
    return sorted(3*k-rank(z[d, i]+z[d, j]+z[d, l])
                  for d in parties for i, j, l in combinations(
                      [h for h in parties if h != d], 3))


def cycle():
    return [(1 << ((j+1) % 5)) | (1 << ((j-1) % 5)) for j in parties]


def field():
    # Two coordinate columns in each party, three slopes in GF(4).
    columns = [1, 2, 4, 8, 1 ^ 4, 2 ^ 8, 1 ^ 8, 2 ^ 12, 1 ^ 12, 2 ^ 4]
    rows = [sum(((c >> i) & 1) << j for j, c in enumerate(columns)) for i in range(4)]
    z = kernel(rows, 10)
    assert len(z) == 6
    zz = [sum(((r >> j) & 1) << (i+4) for i, r in enumerate(z)) for j in range(10)]
    return [columns[2*i:2*i+2]+zz[2*i:2*i+2] for i in parties]

def graded(p, k, n):
    # Total rank of the pencil by separate homogeneous pieces.
    m = 5*k
    a = forms(p, k)
    assert all(xor(t) == 0 for t in zip(*a))
    layers = [[] for _ in range(4*(n-1)+1)]
    for t in product(range(n), repeat=4):
        layers[sum(t)].append(t)
    result = 0
    for source, target in zip(layers, layers[1:]):
        pos = {t: i*m for i, t in enumerate(target)}
        def vectors():
            for t in source:
                shifts = [(i+1, pos[t[:i]+(t[i]+1,)+t[i+1:]])
                          for i in range(4) if t[i]+1 < n]
                for j in range(m):
                    yield xor(a[i][j] << d for i, d in shifts)
        result += rank(vectors())
    return m*n**4-result


def physical(a, k, n):
    # For a graph L=(x,Ax), enforce z'=A x' after legwise shifts.
    m = 5*k
    def shift(i, t):
        if not i:
            return t
        s = n**(i-1)
        return t + s*(1 - n*((t//s) % n == n-1))
    def rows():
        for t in range(n**4):
            for i in range(m):
                v = a[i] << (m*shift(i//k, t))
                for j in range(m):
                    if a[i] >> j & 1:
                        v ^= 1 << (m*shift(j//k, t)+j)
                yield v
    return m*n**4-rank(rows())


def test(p, k, adj=None):
    h = profile(p, k)
    print("k, defect range, graph", k, (min(h), max(h)), adj)
    for n in [2, 4, 8]:
        K = graded(p, k, n)
        if adj is not None and (k == 1 or n < 8):
            assert K == physical(adj, k, n)
        excess = K-k*n**4
        cap = (4*n*n-2*(n%3 == 2))*k
        print(" n, excess, target", n, excess, cap, flush=True)
        if h[0] == k:
            assert excess == cap
        elif n >= 4:
            r = min(h)
            e = (k-r+1)//2
            bound = ((2*n*n+6*n-4)*k+2*(n-1)*(2*n-3)*r-2*(n-1)*(n-2)*e)
            assert excess <= bound
        assert excess <= cap


test(graph(cycle(), 1), 1, cycle())
test(field(), 2)
# A genuinely nonuniform defect profile, plus a tensor product
# exactly on the r=k/2 boundary (two cycles and the field state).
example = [588, 812, 691, 99, 644, 654, 521, 308, 130, 119]
test(graph(example, 2), 2, example)


def stack(p, q, k, l):
    return [a[:k]+[x << (5*k) for x in b[:l]]+
            a[k:]+[x << (5*k) for x in b[l:]] for a, b in zip(p, q)]


cyc = graph(cycle(), 1)
edge = stack(stack(cyc, cyc, 1, 1), field(), 2, 2)
assert set(profile(edge, 4)) == {2}
test(edge, 4)
# Delete one edge, destroying a required pair projection.
wrong = cycle()
wrong[0] ^= 2
wrong[1] ^= 1
try:
    profile(graph(wrong, 1), 1)
except AssertionError:
    print("broken marginal rejected")
else:
    raise AssertionError

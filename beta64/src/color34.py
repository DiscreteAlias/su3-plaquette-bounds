"""Common color state tests on resolved SU(3) vertex sectors."""
from functools import lru_cache
from itertools import combinations, product
from math import gcd, isqrt
from newbase import L, norm, mix, fusion, vv
from star19 import cas
from corners import bounds


def part(s, g, a, b):
    nodes = sum(g, ())
    i, j = nodes[a], nodes[b]
    assert 0 < min(i,j) and max(i, j) < 6 and a != b
    p = s.k['vertex', g]
    k = (int(a//2 == b//2), tuple(sorted(((i, nodes[a ^ 1]), (j, nodes[b ^ 1])))))
    low, high = bounds(i, j, tuple(sorted(x for h, x in enumerate(nodes) if h not in (a, b))))
    d = {p: low}
    if low < high:
        d[s.k['split', g, k]] = high-low
    return d


def singlet(s, g, a, b):
    d = part(s, g, a, b)
    assert d.pop(s.k['vertex', g]) == -1 and list(d.values()) == [9]
    return next(iter(d))


def pairs(s):
    for name in s.k:
        if name[0] != 'vertex':
            continue
        g = name[1]
        nodes = sum(g, ())
        if sorted(nodes) == [0, 0, 1, 1, 2, 2]:
            a = nodes.index(1)
            i, j = [b for b, label in enumerate(nodes) if label == 2]
            yield s.k[name], singlet(s, g, a, i), singlet(s, g, a, j)


def facets(s):
    for p, x, y in pairs(s):
        if x == y:
            continue
        for a, b in product(range(-9, 10), repeat=2):
            if not a*b or gcd(a, b) != 1:
                continue
            q = 9*(a-b)**2 + 4*a*b
            scale = 10**6
            u = isqrt(q*scale**2-1)+1
            yield norm({p: 3*(a+b)*scale+u, x: -6*scale*a, y: -6*scale*b})


@lru_cache(None)
def channels(labels):
    out = {(0, 0)}
    for i in labels:
        out = {z for x in out for z in fusion(x, L[i])}
    return out


@lru_cache(None)
def limits(a, b):
    labels = channels(a)
    if 6 not in b:
        labels = labels.intersection(r[::-1] for r in channels(b))
    assert labels
    v = [3*(sum(cas(L[i]) for i in a)-cas(r)) for r in labels]
    assert all(x.denominator == 1 for x in v)
    return int(min(v)), int(max(v))


def triple(s, p, inds):
    name, g = list_keys(s)[p]
    assert name == 'vertex' and len(set(inds)) == len(inds) == 3
    assert all(type(i) is int and 0 <= i < 6 for i in inds)
    nodes = sum(g, ())
    a = tuple(sorted(nodes[i] for i in inds))
    b = tuple(sorted(x for i, x in enumerate(nodes) if i not in inds))
    assert min(a) > 0 and max(a) < 6
    low, high = limits(a, b)
    d = mix(*[(1, part(s, g, i, j)) for i, j in combinations(inds, 2)])
    return (norm(mix((1, d), (-low, vv(p)))), norm(mix((-1, d), (high, vv(p)))))


@lru_cache(maxsize=1)
def list_keys(s):
    return sorted(s.k, key=s.k.get)


def triples(s):
    for name, p in s.k.items():
        if name[0] != 'vertex':
            continue
        for inds in combinations([i for i, x in enumerate(sum(name[1], ())) if 0 < x < 6], 3):
            for side, row in enumerate(triple(s, p, inds)):
                if row and min(row.values()) < 0:
                    yield [p, list(inds), side], row


def append(s, plan):
    seen = set()
    for row in facets(s):
        key = tuple(sorted(row.items()))
        if key not in seen:
            s.ge('color34.pair', row)
            seen.add(key)
    for p, inds, side in plan:
        assert side in (0, 1)
        s.ge('color34.triple', triple(s, p, inds)[side])

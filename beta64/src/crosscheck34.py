"""Reconstruct cube prices by acting on vertices and a rank-one norm test."""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import permutations, product
from math import gcd
from graph19 import read
import cube34
import cubeall34


def primitive(d):
    g = gcd(*d.values())
    assert g > 0
    return {i: x//g for i, x in d.items() if x}


def frames():
    # Enumerate vertices in binary. The first axis flips the most significant bit.
    edges = [(i, i | bit) for bit in (4, 2, 1) for i in range(8) if not i & bit]
    for mask, perm in product(range(8), permutations((4, 2, 1))):
        vertex = [mask ^ sum(a for j, a in enumerate(perm) if (i >> j) & 1)
                  for i in range(8)]
        edge = [edges.index(tuple(sorted((vertex[a], vertex[b])))) for a, b in edges]
        # Image of the face with last coordinate zero.
        normal, = [bit for bit in (1, 2, 4) if all((vertex[i] ^ mask) & bit == 0
                                                    for i in (0, 2, 4, 6))]
        face = (normal.bit_length()-1)*2 + int(bool(mask & normal))
        yield edge, face


def check_cap(u, groups):
    # B = (17 diag(s) + sqrt(s) sqrt(s)^T)/18.
    # Test the rank-one update of the positive diagonal by a scalar inequality.
    x, y, z = groups
    if not x+y+z:
        return u >= 0
    a, b, c = (18*u-17*v for v in groups)
    return min(a, b, c) > 0 and x*b*c + y*a*c + z*a*b <= a*b*c


def check(s):
    local = defaultdict(list)
    together = defaultdict(list)
    data = read('plans34')
    actions = list(frames())
    assert len({tuple(edges) for edges, _ in actions}) == 48
    assert Counter(face for _, face in actions) == {j: 8 for j in range(6)}
    for key, col in s.k.items():
        if key[0] != 'cube':
            continue
        word = key[1]
        for edges, face in actions:
            w = tuple(word[i] for i in edges)
            assert w >= word

            def bits(*indices):
                return sum(w[i] << j for j, i in enumerate(indices))

            local['G', bits(0, 1, 2, 3)].append((col, bits(4, 5, 8, 9), bits(6, 7, 10, 11), None))
            if bits(0, 2, 4, 6) not in (0, 15):
                continue
            local['Y', bits(1, 3)].append((col, bits(5, 8, 9), bits(7, 10, 11), w[0]))
            i = 8 + int(w[1] < w[3])
            j = 17 - i
            together[col].append((face, w[0], w[1]+w[3], bits(5, i, j), bits(7, i+2, j+2)))
    p, q = 145210970538259, 10**15
    assert cube34.COST*q == p
    for spec in data['cube']:
        name, d, v = spec
        r = Counter()
        for col, a, b, active in local[name, d]:
            h = v[a]*v[b]
            r[col] += h if active is None else (-p*h if active == 0 else q*max(h, 0))
        assert primitive(r) == cube34.row(s, spec)
    for spec in data['joint']:
        r = {}
        for col, terms in together.items():
            f = [0]*6
            vac = 0
            for face, active, d, a, b in terms:
                h = sum(v[a]*v[b] for v in spec[d])
                if active:
                    f[face] += h
                else:
                    vac += h
            g = [max(0, x) for x in f]
            groups = [a+b for a, b in zip(g[::2], g[1::2])]
            u = cubeall34.cap(g)
            assert check_cap(u, groups) and not check_cap(u-1, groups)
            r[col] = q*u-p*vac
        assert primitive(r) == cubeall34.row(s, spec)
    print('Independent cube geometry and six-face norm PASS', flush=True)

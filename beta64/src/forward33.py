"""Arm positivity at all four corners and one retained forward edge."""
from collections import Counter
from itertools import product
import outer32 as o


def far(s, f, d, k):
    terms = [Counter() for _ in range(80)]
    for j, bit in enumerate(o.bits):
        for (t, u), r in o.sets(s, f, d, bit).items():
            corner = u[0] + 2*u[2]
            pos = 16*j if j != k or u[1] == 0 else 64
            terms[pos + 4*t + corner].update(r)
    return terms


def row(s, D, rec):
    f, d, k, c, grams = rec
    assert type(f) is type(d) is type(k) is int
    assert f in range(3) and d in o.DSET and k in range(4)
    assert len(c) == 80 and all(type(w) is int for w in c)
    assert len(grams) == 32
    for group in grams:
        assert len(group) <= 16
        assert all(len(v) == 16 and all(type(w) is int for w in v) for v in group)
    out = Counter()
    for a, b in product(range(16), repeat=2):
        pos = [4*((a >> j & 1) + 2*(b >> j & 1)) for j in range(4)]
        def price(h):
            def slot(j):
                start = 64 if j == k and h & 16 else 16*j
                return start + pos[j] + (h >> j & 1) + 2*(h >> ((j-1) % 4) & 1)
            return sum(c[slot(j)] for j in range(4)) + sum(v[a]*v[b] for v in grams[h])
        j, weight = D[f,d,a,b]
        out[j] += weight * max(price(h) for h in range(32))
    for m, terms in zip(c, far(s, f, d, k), strict=True):
        for j, w in terms.items():
            out[j] -= m*w
    return o.nb.norm(out)


def append(s, plan):
    D = o.p.patch.positions(s)
    for rec in plan:
        s.ge("forward33." + str(rec[0]) + "." + str(rec[1]), row(s, D, rec))

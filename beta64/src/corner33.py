"""Full conditional Gram prices on the 16 joint corner and 16 arm masks."""
from collections import Counter
from itertools import product
import outer32 as o


def row(s, D, rec):
    f, d, c, grams = rec
    assert type(f) is type(d) is int and f in range(3) and d in o.DSET
    assert len(c) == 64 and all(type(w) is int for w in c)
    assert len(grams) == 16
    for group in grams:
        assert len(group) <= 16
        assert all(len(v) == 16 and all(type(w) is int for w in v) for v in group)
    bits = range(4)
    out = Counter()
    for a, b in product(range(16), repeat=2):
        pos = [16*k + 4*((a >> k & 1) + 2*(b >> k & 1)) for k in bits]
        def price(h):
            corners = sum(c[pos[k] + (h >> k & 1) + 2*(h >> ((k-1) % 4) & 1)]
                          for k in bits)
            return corners + sum(v[a]*v[b] for v in grams[h])
        j, weight = D[f,d,a,b]
        out[j] += weight * max(price(h) for h in range(16))
    for m, terms in zip(c, o.far(s, f, d), strict=True):
        for j, w in terms.items():
            out[j] -= m*w
    return o.nb.norm(out)


def append(s, plan):
    D = o.p.patch.positions(s)
    for rec in plan:
        s.ge("corner33." + str(rec[0]) + "." + str(rec[1]), row(s, D, rec))

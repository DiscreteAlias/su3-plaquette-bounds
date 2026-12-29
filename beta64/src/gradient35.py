"""Site reflection with matrix-valued factors on fixed plaquettes."""
from functools import lru_cache
from itertools import product
from math import prod
import numpy as np
import proved


@lru_cache(None)
def factor(q):
    if q in ('T', 'V', 'I'):
        return proved.tensor(q)
    assert q in ('D', '+', '-')
    # Rows and columns are traceless U and its adjoint, scaled by 3.
    h = np.zeros((7, 2, 2), dtype=np.int64)
    h[0] = 8*np.eye(2, dtype=np.int64)
    h[5] = -np.eye(2, dtype=np.int64)
    h[3, 0, 1], h[2, 0, 1] = 2, -4
    h[4, 1, 0], h[1, 1, 0] = 2, -4
    if q == 'D':
        return h
    sign = 1 if q == '+' else -1
    return (h[:, :1, :1]+sign*(h[:, 0:1, 1:2]+h[:, 1:2, 0:1])//2)


@lru_cache(None)
def group(mask):
    # Group by orbit and multiset of coefficients charged for deleted weights.
    alpha = proved.alphas()
    tri = [0, 1, 1, 3, 3, 5, 6]
    ix, n = proved.baseidx()
    tags, endpoints, ids = {}, [], []
    for word in product(range(7), repeat=4):
        lab = tuple(sorted(tri[j] for j, keep in zip(word, mask) if keep))
        if lab not in tags:
            tags[lab] = len(tags)
            if 6 in lab:
                lo = hi = 0
            else:
                lo = proved.P // prod(alpha[j][1] for j in lab)
                v = proved.F(proved.P)/prod(alpha[j][0] for j in lab)
                hi = proved.ceil(v.numerator, v.denominator)
                assert 0 < lo <= hi <= lo+2
            endpoints.append((int(lo), int(hi)))
        ids.append(tags[lab])
    z = ix*len(tags)+np.tile(ids, 49)
    codes, sub = np.unique(z, return_inverse=True)
    return sub.ravel(), [(int(j//len(tags)), *endpoints[j%len(tags)]) for j in codes]


def row(layout, vec):
    assert len(layout) == 4 and set(layout) <= set('TIVD+-')
    assert set(layout) & set('D+-')
    A = [factor(q) for q in layout]
    shape = [7]+[t.shape[1] for t in A]
    assert len(vec) == prod(shape) and all(type(a) is int and abs(a) <= 10000 for a in vec)
    mag = max(map(abs, vec))**2
    # Each factor has coefficient l1 norm at most 16 per output label.
    assert mag and 7**6*16**4*mag < 2**63
    x = np.array(vec, dtype=np.int64).reshape(shape)
    y = np.multiply.outer(x, x).transpose(0, 5, 1, 6, 2, 7, 3, 8, 4, 9)
    for t in A:
        assert max(np.sum(abs(t), axis=(1, 2))) <= 16
        y = np.tensordot(y, t, axes=([2, 3], [1, 2]))
    sub, codes = group(tuple(q in 'TD+-' for q in layout))
    packed = np.zeros(len(codes), dtype=np.int64)
    np.add.at(packed, sub, y.ravel())
    out = [0]*1523
    for j in np.flatnonzero(packed):
        i, lo, hi = codes[j]
        if i != 1523:
            a = int(packed[j])
            out[i] += a*(hi if a > 0 else lo)
    n = proved.baseidx()[1]
    return {4735+i: u for i, a in enumerate(out) if a and
            (u := proved.ceil(a*10**11, int(n[i])*proved.P*mag))}


def append(s, plan):
    proved.setkeys(s.k)
    for layout, vec in plan:
        s.ge('gradient35.'+layout, row(layout, vec))

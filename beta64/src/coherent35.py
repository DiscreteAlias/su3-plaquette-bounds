"""Charge all six conditional vacuum-to-trace coherences on a common cube."""
from functools import lru_cache
import cubeall34
from cube34 import COST
import newbase as nb

SCALE = 100000

@lru_cache(None)
def classes():
    # A class is the eight triples (d,a,b) in row-major order with multiplicity.
    terms = {}
    for word, lines in cubeall34.entries().items():
        faces = {}
        for face, bit, d, a, b in lines:
            faces.setdefault((face, bit), []).append(64*d+8*a+b)
        terms[word] = [(face, bit, tuple(sorted(t))) for (face, bit), t in faces.items()]
    kinds = sorted({key for lines in terms.values() for _, _, key in lines})
    assert len(kinds) == 51 and all(len(t) == 8 for t in kinds)
    index = {v:i for i,v in enumerate(kinds)}
    return kinds, {w:[(j, bit, index[t]) for j, bit, t in lines] for w, lines in terms.items()}


def entries(plan):
    assert len(plan) == 3
    out = []
    for group in plan:
        assert len(group) <= 8
        assert all(len(v) == 8 and all(type(x) is int for x in v) for v in group)
        out.extend(sum(v[i]*v[j] for v in group) for i in range(8) for j in range(8))
    return out


def row(s, rec):
    f, b, z = rec
    F, B = entries(f), entries(b)
    kinds, terms = classes()
    assert len(z) == len(kinds) and all(type(t) is int and t > 0 for t in z)
    V, H = [], []
    for key, t in zip(kinds, z):
        a = sum(F[i] for i in key)
        u = sum(B[i] for i in key)
        g = abs(a-2*u)
        V.append(2*SCALE*(a-u)-g*((SCALE*SCALE+t-1)//t))
        H.append(max(0,2*SCALE*u+g*t))
    result = {}
    for w, lines in terms.items():
        vacuum = 0
        weights = [0]*6
        for j, bit, k in lines:
            if bit:
                weights[j] = H[k]
            else:
                vacuum += V[k]
        result[s.k['cube', w]] = COST.denominator*cubeall34.cap(weights)-COST.numerator*vacuum
    return nb.norm(result)


def append(s, plan):
    for rec in plan:
        r = row(s, rec)
        assert r
        s.ge('coherent35', r)

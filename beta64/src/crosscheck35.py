"""Cross-check cube geometry and the 35th layer's local examples."""
from collections import defaultdict
from functools import lru_cache
from crosscheck34 import frames, check_cap, primitive
import paired35


def classes(s):
    """Recompute the eight contributions to each monochromatic face from vertices."""
    result = {}
    signatures = set()
    for key, col in s.k.items():
        if key[0] != 'cube':
            continue
        rec = defaultdict(list)
        for transform, face in frames():
            w = [key[1][i] for i in transform]
            if len(set(w[0:8:2])) > 1:
                continue
            first, last = ([8,9] if w[1] >= w[3] else [9,8])
            x = w[5]+2*w[first]+4*w[last]
            y = w[7]+2*w[first+2]+4*w[last+2]
            rec[face, w[0]].append((w[1]+w[3], x, y))
        result[col] = {k:tuple(sorted(group)) for k, group in rec.items()}
        signatures.update(result[col].values())
    assert len(result) == 144 and len(signatures) == 51
    assert all(len(v) == 8 for v in signatures)
    return result, sorted(signatures)


@lru_cache(None)
def cap(totals):
    lo = max(totals)-1
    hi = sum(totals)
    while hi-lo > 1:
        m = (lo+hi)//2
        if check_cap(m, totals):
            hi = m
        else:
            lo = m
    assert check_cap(hi, totals) and not check_cap(hi-1, totals)
    return hi


def check_cube(s, plan, actual):
    records, signatures = classes(s)
    assert len(actual) == len(plan) == 221
    scale = 100000
    for (p, q, k), row in zip(plan, actual, strict=True):
        amounts = {}
        for sig, t in zip(signatures, k, strict=True):
            f, b = (sum(v[i]*v[j] for d, i, j in sig for v in group[d]) for group in (p, q))
            overlap = abs(f-2*b)
            l = -(-(scale**2)//t)
            assert (l-1)*t < scale**2 <= l*t
            amounts[sig] = (2*scale*(f-b)-l*overlap, max(0, 2*scale*b+t*overlap))
        alt = {}
        for col, entry in records.items():
            charge = [0, 0, 0]
            vacuum = 0
            for (face, active), sig in entry.items():
                u, v = amounts[sig]
                if active:
                    charge[face//2] += v
                else:
                    vacuum += u
            alt[col] = 10**15 * cap(tuple(charge)) - 145210970538259*vacuum
        assert primitive(alt) == row
    cap.cache_clear()


def strictness():
    paired35.strictness()
    # Formal character data from the last example in the gradient note.
    z = 6
    sextet, adjoint = z*z-z, z*z-1
    v = [1, z, z]
    T = [[1, z, z], [z, adjoint+1, sextet+z], [z, sextet+z, adjoint+1]]
    assert T == [[i*j for j in v] for i in v]
    assert 8-adjoint < 0
    # Check symmetry and the attenuation with node spacing.
    assert paired35.coupling(10, 0) == paired35.coupling(0, 10)
    assert paired35.coupling(-8, 8) < paired35.coupling(-4, 4) < 1

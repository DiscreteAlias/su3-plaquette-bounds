"""A square on three of the four reflection-plane faces."""
from fractions import Fraction as Q
from itertools import product
from math import ceil, floor

if not __debug__:
    raise SystemExit('Enable assertions.')
if __name__ == '__main__':
    from pathlib import Path
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parent))
from graph19 import read
from boundary35 import observable_maps
from delete35 import times
import proved


def vector():
    one, z = (9, 0, 0), (-3, 2, 2)
    out = []
    for a in range(7):
        for i, j, k in product(range(3), repeat=3):
            f = z[i]*one[j]+one[i]*z[j]
            g = z[i]*z[j]
            h = one[i]*one[j]
            u, v = one[k], z[k]
            if a == 5:
                t = (12*u+16*v)*f-(34*u+41*v)*g
            elif a == 6:
                t = -(7*u+10*v)*h+(9*u+18*v)*f-23*u*g
            else:
                t = (1, -4, -4, 0, 0)[a]*(u+2*v)*g
            out.append(t)
    return out


def row(keys):
    proved.setkeys(keys)
    return proved.exactrow((3, 1, 0), vector(), scale=10**18)


def enclosures(keys, x):
    """Group the axial masses before multiplying out the centered moments."""
    proved.setkeys(keys)
    ix, sizes = proved.baseidx()
    assert all(96 % int(n) == 0 for n in sizes[:-1])
    masses = [a*(96//int(b)) for a, b in zip(x[4735:6258], sizes[:-1], strict=True)]+[0]
    # Coefficients indexed by the axial label and the powers of z,t,r.
    terms = [(0, 1, 1, 0, 1), (1, 1, 1, 0, -4), (2, 1, 1, 0, -4),
             (0, 1, 1, 1, 2), (1, 1, 1, 1, -8), (2, 1, 1, 1, -8),
             (5, 1, 1, 0, -34), (5, 1, 1, 1, -41),
             (6, 0, 0, 0, -7), (6, 0, 0, 1, -10), (6, 1, 1, 0, -23)]
    for i, j in [(0, 1), (1, 0)]:
        terms.extend([(5, i, j, 0, 12), (5, i, j, 1, 16),
                      (6, i, j, 0, 9), (6, i, j, 1, 18)])
    slots = ix.reshape((7,)*6)
    h = list(observable_maps())
    lo, hi = [0]*3, [0]*3
    scale = 10**30
    for u, v, w in product(range(6), repeat=3):
        # The coefficient on the unresolved plane label is identically zero.
        block = [[sum(masses[int(q)] for q in slots[a, b, u, v, w]) for b in range(7)]
                 for a in range(7)]
        totals = {}
        for a, i, j, k, f in terms:
            for b, l, m, n, g in terms:
                key = i+l, j+m, k+n
                totals[key] = totals.get(key, 0)+f*g*block[a][b]
        for (i, j, k), weight in totals.items():
            if weight:
                p, q = times(h[i][u], h[j][v], h[k][w])
                low, high = floor(p*scale), ceil(q*scale)
                lo[k] += min(low*weight, high*weight)
                hi[k] += max(low*weight, high*weight)
    den = x[keys['old', 'one']]*96*scale
    return [(Q(a, den), Q(b, den)) for a, b in zip(lo, hi, strict=True)]


def check(keys):
    g = vector()
    assert len(g) == 189 and max(map(abs, g)) == 5994
    test = row(keys)
    assert len(test) == 1191
    span = max(test.values())-min(test.values())
    for name, endpoint, radius, ratio in [
            ('improved37', '-0.00051077390463', '0.0000164432', '1.01265'),
            ('point37', '-0.00003051728670', '0.0000009824', '1.00095')]:
        x = read(name)
        unit = x[keys['old', 'one']]
        assert sum(x[4735:6258]) == unit > 0 and min(x) >= 0
        dot = sum(x[j]*v for j, v in test.items())
        upper = Q(dot*5994**2, unit*729**2*10**18)
        assert upper < Q(endpoint)
        assert -2*dot > Q(radius)*unit*span
        parts = enclosures(keys, x)
        lo, hi = map(sum, zip(*parts))
        assert lo <= upper and hi < Q(endpoint)
        assert abs(hi-upper)<Q(1, 10**15)
        a, b, c = parts
        # The middle entry is the entire cross term, twice the pairing.
        assert a[0]>0 and c[0]>0 and b[1]<0
        assert b[1]**2 > 4*Q(ratio)*a[1]*c[1]
        print('Three-face exclusion', name, 'square below', endpoint,
              'squared ratio above', ratio, flush=True)
    print('Three-face square excludes both two-face witnesses PASS', flush=True)


if __name__ == '__main__':
    from check_path31 import Quick
    check(Quick().k)

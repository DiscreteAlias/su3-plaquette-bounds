"""A two-face square on the same fixed plane, with all other columns free."""
from fractions import Fraction as Q
from functools import lru_cache
from math import ceil

if not __debug__:
    raise SystemExit('Enable assertions.')
if __name__ == '__main__':
    from pathlib import Path
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parent))

from graph19 import read
import boundary35
from delete35 import plus, scaled, times
import proved

SCALE = 10**22


@lru_cache(None)
def entries():
    # z and t are the two centered trace variables. F=z+t, G=zt.
    a, b, c = boundary35.observable_maps()
    return [[(plus(times(c[i], a[j]), times(a[i], c[j]), scaled(times(b[i], b[j]), 2)),
              plus(times(c[i], b[j]), times(b[i], c[j])),
              times(c[i], c[j])) for j in range(7)] for i in range(7)]


def envelope(keys):
    """An integer upper envelope per orbit for the integral of (2 F-5 G)^2."""
    proved.setkeys(keys)
    ix, sizes = proved.baseidx()
    assert all(96 % int(t) == 0 for t in sizes[:-1])
    coeff = {}
    for i, block in enumerate(entries()):
        for j, (a, b, c) in enumerate(block):
            value = plus(scaled(a, 4), scaled(b, -20), scaled(c, 25))
            coeff[i, j] = ceil(SCALE*value[1])
    totals = [0]*1524
    for (i, j), v in coeff.items():
        for slot in ix.reshape(7, 7, 7, 7, 49)[5, 5, i, j]:
            totals[int(slot)] += v
    return {4735+k: m*(96//int(sizes[k])) for k, m in enumerate(totals[:1523]) if m}


def matrix(keys, point):
    # Independently group the ordered masses before multiplying by intervals.
    proved.setkeys(keys)
    ix, sizes = proved.baseidx()
    assert all(96 % int(t) == 0 for t in sizes[:-1])
    mass = [Q(value, int(size)*point[keys[('old', 'one')]])
            for value, size in zip(point[4735:6258], sizes[:-1], strict=True)]+[Q(0)]
    obs = ix.reshape(7, 7, 7, 7, 7, 7)[5, 5]
    terms = [(sum(mass[int(index)] for index in obs[i, j].flat), block)
             for i, r in enumerate(entries()) for j, block in enumerate(r)]
    return tuple(plus(*(scaled(u[h], v) for v, u in terms)) for h in range(3))


def row(keys):
    # Expand 81*(2 F-5 G) in the two character triples and square it
    # through the independent site-reflection product table.
    g = [0]*45+[-153, 66, 66, 66, -20, -20, 66, -20, -20]+[0]*9
    proved.setkeys(keys)
    return proved.exactrow((2, 2, 0), g, scale=10**18)


def check(keys):
    x = read('feasible36')
    unit = x[keys[('old', 'one')]]
    assert sum(x[4735:6258]) == unit > 0 and min(x) >= 0
    a, b, c = matrix(keys, x)
    assert min(a[0], b[0], c[0]) > 0
    assert b[0]**2 > Q('2.70536')*a[1]*c[1]
    assert b[1]**2 < Q('2.70537')*a[0]*c[0]
    square = plus(scaled(a, 4), scaled(b, -20), scaled(c, 25))
    assert Q('-0.0001162771460') < square[0] <= square[1] < Q('-0.0001162771459')

    r, other = row(keys), envelope(keys)
    assert len(r) == 131 and r.keys() == other.keys()
    scale = Q(153**2, 10**18*81**2)
    assert max(abs(scale*v-Q(other[j], 96*SCALE)) for j, v in r.items()) < Q(4, 10**18)
    dot = sum(x[j]*v for j, v in r.items())
    assert square[0] <= dot*scale/unit < Q('-0.0001162771459')
    assert -dot > Q('0.0000529912')*unit*max(map(abs, r.values()))
    assert min(r.values()) < 0 < max(r.values())
    span = max(r.values())-min(r.values())
    assert -2*dot > Q('0.0000784947')*unit*span
    print('Opposite-face exclusion PASS on 131 coordinates, normalized radius 0.0000784947',
          flush=True)


if __name__ == '__main__':
    from check_path31 import Quick
    check(Quick().k)

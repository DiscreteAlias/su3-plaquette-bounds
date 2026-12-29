"""A one-coordinate outer moment test and its exact separating direction."""
from fractions import Fraction as Q
from hashlib import sha256
from math import comb
from pathlib import Path
import runpy
import sys

if not __debug__:
    raise SystemExit("Enable assertions.")
if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np
import delete35 as d
import proved
from graph19 import read


def enclosure():
    # Use the same degree-18 polynomial as the independent pressure check.
    path = Path(__file__).resolve().parents[2] / 'pressure' / 'check_pointwise.py'
    assert sha256(path.read_bytes()).hexdigest() == (
        '32b9e789e9f00061f11362c843a0a876e0920d2ad316e126c4ea731c77e96b3e')
    check = runpy.run_path(str(path))
    assert check['BETA'] == d.B == Q(32, 5)
    raw = check['WEIGHTS'][d.B, 18]
    eps = Q(1, 4000000000)
    assert len(raw) == 19
    check['weight_check'](d.B, raw, eps)
    lo, hi = (1-eps)*d.c[0], (1+eps)*d.c[1]
    assert 0 < lo < hi and hi/lo-1 < Q(5001, 10**13)

    # Supply the linear map in the normalized variable z = (4x-1)/3.
    p = [Q(u, 10**18) for u in raw]
    az = [sum(p[j]*comb(j, k)*Q(3**k, 4**j) for j in range(k, 19))
          for k in range(19)]
    for x in (Q(i, 16) for i in range(-8, 11)):
        assert sum(a*x**j for j, a in enumerate(p)) == sum(
            a*((4*x-1)/3)**j for j, a in enumerate(az))

    # A rational quadratic below the polynomial on the full interval.
    q = [Q(99999999, 10**8)*t for t in (1, d.B, Q(8963, 1000))]
    rem = p.copy()
    for i in range(3):
        rem[i] -= q[i]
    assert check['prove_positive'](check['bernstein'](rem), depth=24) == 14
    return lo, hi, az, q


def blocks():
    # Columns span the +/- eigenspaces of simultaneous conjugation.
    e = np.eye(7, dtype=np.int64)
    pos = np.array([e[0], e[1]+e[2], e[3]+e[4], e[5], e[6]]).T
    neg = np.array([e[1]-e[2], e[3]-e[4]]).T
    bar = list(proved.bar)
    assert np.array_equal(pos[bar], pos) and np.array_equal(neg[bar], -neg)
    u = np.column_stack((pos, neg))
    assert np.array_equal(u.T@u, np.diag([1, 2, 2, 1, 1, 2, 2]))
    assert [(10*k, 9*k) for k in (pos.shape[1], neg.shape[1])] == [(50, 45), (20, 18)]
    assert 16*sum(b.shape[1]*(b.shape[1]+1)//2 for b in (pos, neg)) == 288
    return pos, neg


def slices(trial, denom):
    # Each ordered entry is an orbit mass divided by its multiplicity.
    # The final dummy index stands for configurations of zero mass.
    ix, n = proved.baseidx()
    assert all(96 % int(k) == 0 for k in n[:-1])
    masses = [trial[4735+i] for i in range(1523)]
    assert all(type(x) is int and x >= 0 for x in masses)
    ordered = [m*(96//int(k)) for m, k in zip(masses, n)] + [0]
    values = np.array(ordered, dtype=object)[ix].reshape(7, 7, 7, -1).sum(axis=3)
    assert values.sum() == 96*sum(masses)
    bar = list(proved.bar)
    assert np.array_equal(values, values.transpose(1, 0, 2)[:, :, bar])
    assert np.array_equal(values, values[bar][:, bar][:, :, bar])
    return values, 96*denom


def observable_maps():
    # For each j, the pair of endpoints at slot i bounds the coefficient
    # of C_i in S_j. W itself has coefficient one in all seven slots.
    for a, b, c in [(1, 0, 0), (Q(-1, 3), Q(4, 3), 0),
                    (Q(1, 9), Q(-8, 9), Q(16, 9))]:
        row = []
        for i in range(6):
            x = a*int(i == 0)+b*d.h[i]+c*d.hh[i]
            row.append(tuple(sorted(x/u for u in d.a[i])))
        yield row+[(Q(0), Q(0))]


def check(keys, plane_rows=None):
    proved.setkeys(keys)
    lo, hi, az, q = enclosure()
    pos, neg = blocks()
    # Use the same axial direction as one row of the unrestricted refit.
    v = neg@np.array([5344, 10000], dtype=np.int64)
    test = ['DIII', -1, 0, v.tolist()]
    assert test in read('plans35')['plane']
    row = d.row(*test)
    assert len(row) == 971 and max(map(abs, row.values())) == 934061786706
    if plane_rows is not None:
        assert row in plane_rows
    maps = tuple(observable_maps())
    assert all(col == [col[i] for i in proved.bar] for col in maps)
    # Cross-check the degree-two map by converting q to powers of z.
    qz = [q[0]+q[1]/4+q[2]/16, 3*q[1]/4+3*q[2]/8, 9*q[2]/16]
    coeff = []
    for i in range(6):
        t = q[0]*int(i == 0)+q[1]*d.h[i]+q[2]*d.hh[i]
        assert t > 0 and d.a[i][0] > 0
        coeff.append((hi-t/d.a[i][0], hi-t/d.a[i][1]))
    coeff.append((hi, hi))
    assert all(0 <= a <= b <= hi for a, b in coeff)
    assert coeff == [coeff[i] for i in proved.bar]
    for i, (a, b) in enumerate(coeff):
        lower, upper = d.plus(*(d.scaled(m[i], t) for m, t in zip(maps, qz)))
        assert hi-upper <= a <= b <= hi-lower
    for name, radius in [('trial35', Q(1, 1000)), ('witouter32', Q(1, 5000))]:
        trial = read(name)
        c, scale = slices(trial, trial[keys['old', 'one']])
        assert scale > 0
        # For each conjugate pair only its sum enters the maps.
        for i in (0, 1, 3, 5, 6):
            joint = c[:, :, i]+c[:, :, proved.bar[i]]
            assert (joint == joint.T).all() and not (pos.T@joint@neg).any()
        score = Q(0)
        for i in range(7):
            x = int(v@c[:, :, i]@v)
            score += x*coeff[i][int(x > 0)]
        score /= scale*10000**2
        # Every orbit coefficient has absolute value <= hi.
        assert score+hi*radius < 0
        # The actual directed row in the LP independently excludes the same ball.
        residual = sum(x*trial[i] for i, x in row.items())
        assert residual+radius*trial[keys['old', 'one']]*max(map(abs, row.values())) < 0
        print('One-face exclusion in vertex l1 ball', name, radius, flush=True)
    print('Moment matrices 50, 45, 20, 18 and 288 free entries PASS', flush=True)


if __name__ == '__main__':
    from check_path31 import Quick
    check(Quick().k)

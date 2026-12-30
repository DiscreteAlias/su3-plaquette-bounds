"""Enclose a common two-face representation at an exact linear point."""
from fractions import Fraction as Q
from functools import lru_cache
from math import ceil
import numpy as np
import two37 as base
import proved
import boundary35
import delete35 as d
from graph19 import read
import benchmark36 as bm

P = base.PREC
UPPER = Q('0.50248478340765')


def target(keys, point, sector):
    proved.setkeys(keys)
    one = point[keys['old', 'one']]
    ix, n = proved.baseidx()
    values = point[4735:6258]
    assert len(values)==1523 and min(values)>=0 and sum(values)==one>0
    assert all(96%int(a)==0 for a in n[:-1])
    ordered = [t*(96//int(a)) for t, a in zip(values, n[:-1], strict=True)]+[0]
    C = np.array(ordered, dtype=object)[ix].reshape(7, 7, 7, 7, 49).sum(axis=4)
    assert np.array_equal(C, C.swapaxes(2, 3))
    # Simultaneous conjugation of all four labels and axial transposition
    # preserve the measured blocks after summing with the real weights.
    bar = list(proved.bar)
    assert C.sum() == 96*one
    assert np.array_equal(C, C[bar][:, bar][:, :, bar][:, :, :, bar])
    assert np.array_equal(C, C.swapaxes(0, 1)[:, :, bar][:, :, :, bar])
    assert all(v == [v[i] for i in bar] for v in base.cone36.coefficients())
    U = boundary35.blocks()[sector].astype(object)
    # Extract all upper triangular entries in this congruence basis.
    V = U.T@C.transpose(2, 3, 0, 1)@U
    i, j = np.triu_indices(U.shape[1])
    v = V[:, :, i, j].reshape(49, -1)
    lo, hi = base.products().transpose(3, 0, 1, 2).reshape(2, 10, 49)
    left = lo@v.clip(min=0)+hi@v.clip(max=0)
    right = hi@v.clip(min=0)+lo@v.clip(max=0)
    assert np.all(left<=right)
    den = 96*one
    return left.ravel()//den, -((-right.ravel())//den)


@lru_cache(maxsize=4096)
def functions(t, scale):
    assert type(t) is int and -scale<=t<=scale
    z = Q(t, scale)
    i = Q(1)+z
    u, v = base.left_weight(i.numerator, 2*i.denominator)
    return (Q(1), Q(1)), (z, z), (z*z, z*z), (Q(u, P), Q(v, P))


def column(pair, direction, scale):
    assert len(pair)==2 and any(direction)
    assert all(type(q) is int and abs(q)<=scale for q in direction)
    a, b = [functions(z, scale) for z in pair]
    lower, upper = [], []
    for i, j in base.PAIRS:
        q = d.scaled(d.plus(d.times(a[i], b[j]), d.times(a[j], b[i])), Q(1, 2))
        for k, u in enumerate(direction):
            for v in direction[k:]:
                lo, hi = d.scaled(q, Q(u*v, scale**2))
                lower.append(int(lo*P//1))
                upper.append(ceil(hi*P))
    return lower, upper


def positive(keys, point, sector, data):
    """Bound the inverse error on the full matching system in one sector."""
    n = (5, 2)[sector]
    k = 10*(n*(n+1)//2)
    scale, atoms, den, weight, inverse = data
    assert type(scale) is int and scale>0 and type(den) is int and den>0
    assert len(atoms)==len(weight)==len(inverse)==k
    assert all(len(v)==n for pair, v in atoms)
    assert all(type(w) is int and w>0 for w in weight)
    assert all(len(row)==k and all(type(a) is int for a in row) for row in inverse)
    b, c = target(keys, point, sector)
    mats = [column(pair, v, scale) for pair, v in atoms]
    A, H = np.array(mats, dtype=object).transpose(1, 2, 0)
    assert A.shape==(k, k) and np.all(H>=A)
    w = np.array(weight, dtype=object)
    R = np.array(inverse, dtype=object)
    # Both right-hand side and basis use the common outward scale P.
    # The approximate inverse and weights use the stored denominator.
    unit = P*den
    T = abs(R)@(H-A)
    eta = max((abs(unit*np.eye(k, dtype=object)-R@A)+T).sum(axis=1))
    assert eta<unit
    e = max(abs(R@(den*b-A@w))+abs(R)@(den*(c-b))+T@w)
    gap = Q(min(weight), den)-Q(e, den*(unit-eta))
    assert gap>0
    return gap


def signed_trial(s, point):
    from pathlib import Path
    path = Path(__file__).resolve().parents[1]/'search'/'trial37.npz'
    den, raw = read('trial37')
    assert isinstance(den, int) and len(raw) == 46052 and all(type(v) is int for v in raw)
    with np.load(path, allow_pickle=False) as data:
        x = data['x']
        assert x.shape == (53860,) and data['row'].shape == (181584,)
        assert np.isfinite(x).all() and np.isfinite(data['row']).all()
        for i, n, m in [(0, 5, 2420), (1, 2, 5388)]:
            loc, vec = data[f'b{i}_0'], data[f'b{i}_1']
            assert loc.shape == (m, 2) and vec.shape == (m, n)
            assert np.max(abs(loc)) <= 1 and np.all(np.max(abs(vec), axis=1) == 1)
        trial = [float(t).as_integer_ratio() for t in x[:46052]]
    assert den == max(k for _, k in trial)
    assert all(y*k == t*den for y, (t, k) in zip(raw, trial, strict=True))
    unit = point[s.one]
    movement = max(abs(u*den-v*unit) for u, v in zip(point, raw, strict=True))
    assert sum(v < 0 for v in raw) == 20
    assert movement*10**12 < 3*unit*den


def check(s):
    x = read('point37')
    tight, y, score = bm.linear(s, x)
    assert tight == 460 and min(x)>0
    assert y == Q(768113116896016282741562166800778489919, 1934281311383406679529881600000000000000)
    assert Q('0.50248481662623') < score < Q('0.50248481662624')
    signed_trial(s, x)
    data = read('atoms37')
    assert len(data) == 2
    for i, bound in enumerate((Q('0.0000000043'), Q('0.0000000703'))):
        assert positive(s.k, x, i, data[i]) > bound
    print('Repaired two-face point passes all original rows and both matching systems', flush=True)

    old = read('feasible36')
    z = read('improved37')
    tight, charge, score2 = bm.linear(s, z)
    assert min(z)>0 and tight == 460
    assert charge == Q(30724505999007219796375013855230361106841, 77371252455336267181195264000000000000000)
    a, b, c = x[s.one], old[s.one], z[s.one]
    assert all(40*a*b*y == (39*b*w+a*v)*c for w, v, y in zip(x, old, z, strict=True))
    assert Q('0.50248478340764') < score2 < UPPER < score
    data = read('weights37')
    assert len(data) == 2
    for i, bound in enumerate((Q('0.0000000129'), Q('0.0000000739'))):
        assert positive(s.k, z, i, data[i]) > bound
    try:
        positive(s.k, old, 1, data[1])
    except AssertionError:
        pass
    else:
        raise AssertionError('Accepted the joint odd representation at the excluded old point')
    print('Interpolated two-face point passes all original rows and both matching systems', flush=True)


def prices(s):
    assert len(s.rows) == bm.COUNT+6
    for name in ('point37', 'improved37'):
        x = read(name)
        assert all(bm.dot(row, x)>0 for row in s.rows[bm.COUNT:])


def bracket(floors):
    import solution36
    lower = floors['full37']
    assert UPPER-lower == Q('0.00000012363349')
    assert lower-solution36.UPPER == Q('0.00000117189154')
    assert UPPER-floors['measure36'] == Q('0.00000135756643')
    assert lower-floors['measure36'] == Q('0.00000123393294')
    print('0.50248465977416 < two-face minimum < 0.50248478340765 PASS')
    print('0.00000117189154 < gain over one face < 0.00000135756643 PASS', flush=True)

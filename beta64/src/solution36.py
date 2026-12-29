"""Verify one common extension and two lower prices for the entire moment cone."""
from fractions import Fraction as Q
import benchmark36 as bm
import cone36
from graph19 import read

UPPER = Q('0.50248348788262')
OLD_UPPER = Q('0.50248153281360')


def append(s):
    x = read('feasible36')
    tight, y, score = bm.linear(s, x)
    assert min(x) > 0 and tight == 460
    assert y == Q(15361888801251695389081787, 38685626227668133590597632)
    assert Q('0.50248348788261') < score < UPPER
    unit = x[s.one]
    den, raw = read('search36')
    assert type(den) is int and den == 2**101 and raw[s.one] == den
    assert len(raw) == len(x) and all(type(v) is int for v in raw)
    assert sum(v < 0 for v in raw) == 1
    assert max(abs(u*den-v*unit) for u, v in zip(x, raw))*10**12 < 3*den*unit

    # The same point must admit both positive extensions. No sector can
    # adjust the vertex masses independently of the other.
    atoms = read('atoms36')
    assert len(atoms) == 2
    for i, bound in enumerate((Q(1, 10**8), Q(17, 10**7))):
        assert cone36.representation(s.k, x, unit, i, atoms[i]) > bound
    old = read('feasible35')
    motion = sum(abs(u*old[s.one]-v*unit) for u, v in zip(x[4735:6258], old[4735:6258]))
    distance = Q(motion, unit*old[s.one])
    assert Q('0.03095338346') < distance < Q('0.03095338347')
    try:
        cone36.representation(s.k, old, old[s.one], 1, atoms[1])
    except AssertionError:
        pass
    else:
        raise AssertionError('Accepted the odd extension at the excluded earlier point')
    print('Joint point passes all original rows and both moment extensions', flush=True)

    for key, expected, size in [('directprice36', [1, 19], 1523), ('price36', [1, 75], 1015)]:
        groups = read(key)
        row, leaves = bm.price(s.k, groups)
        assert leaves == expected and len(row) == size
        assert bm.dot(row, old) < 0 < bm.dot(row, x)
        if key == 'price36':
            assert not any(t for g in groups[0] for r in g for t in r)
        s.rows.append(row)
        s.tags.append(key)
        print('Full interval price', key, 'terminal intervals', leaves, flush=True)
    assert len(s.rows) == len(s.tags) == bm.COUNT+2


def bracket(floors):
    # Called only after checking both dual evaluators and both primal points.
    new, old = floors['measure36'], floors['block35']
    assert new > OLD_UPPER
    assert OLD_UPPER-old == Q('0.00000005561062')
    assert UPPER-new == Q('0.00000006204140')
    assert new-OLD_UPPER == Q('0.00000189302762')
    assert UPPER-old == Q('0.00000201067964')
    print('0.50248342584122 < joint minimum < 0.50248348788262 PASS')
    print('0.00000189302762 < gain in minimum < 0.00000201067964 PASS', flush=True)

"""Extend the ordered 6.4 model using twelve-link and color tests."""
from collections import Counter
from graph19 import read
import blocks21
import color34
import cube34
import cubeall34
import pair19
import proved

START = 160801
FIRST = 165301
END = 165453


def repair_control(s, z):
    """A two-channel cut is repairable if imposed on its own."""
    assert len(s.rows) >= 131138 and len(s.eq) == 10570
    axes = list(color34.pairs(s))
    assert (4792, 9040, 9042) in axes and (4882, 9236, 9238) in axes
    assert 9*z[9040] + 5*z[9042] > 10*z[4792] > 0
    delta = z[9040] - z[9042]
    change = {9040: -delta, 9042: delta, 9236: 2*delta, 9241: 2*delta,
              9238: -2*delta, 9239: -2*delta}
    x = [2*a+change.get(j, 0) for j, a in enumerate(z)]
    assert all(0 <= a <= limit*x[s.one] for a, limit in zip(x, s.limits, strict=True))
    assert x[s.y]*z[s.one] == z[s.y]*x[s.one]
    assert all(dot(r, x) == 0 for r in s.eq)
    assert all(dot(r, x) >= 0 for r in s.rows[:131138])
    for i, j, k in axes:
        p, a, b = x[i], x[j], x[k]
        assert 72*(a+b-p)**2+9*(a-b)**2 <= 8*p*p
    assert all(dot(row, x) >= 0 for row in color34.facets(s))
    print('Repair at unchanged objective PASS (original 131138 rows)')


def dot(row, z):
    return sum(v*z[i] for i, v in row.items())


def append(s):
    assert (len(s.rows), len(s.eq), len(s.k)) == (START, 10570, 46052)
    z = read('witouter32')
    repair_control(s, z)
    data = read('plans34')
    single = data['cube']
    assert Counter(name for name, _, _ in single) == {'G': 196, 'Y': 46}
    cube34.append(s, single)
    projected = cube34.exclusion(s, single, data['exclusion'], z)
    assert len(projected) == 1146 and dot(projected, z) < 0
    print('Cube elimination PASS (144 removed, 1146 retained)')
    assert len(data['triples']) == 413
    color34.append(s, data['triples'])
    assert len(s.rows) == 161896
    B = blocks21.original(s) + blocks21.additional(s)
    assert len(B) == 2570 and len(data['reflection']) == 3405
    blocks21.impose_blocks(s, B, data['reflection'])
    assert len(s.rows) == FIRST
    joint = data['joint']
    assert len(joint) == 99
    cubeall34.append(s, joint)
    assert cubeall34.strictness(s, joint) == -119509035380467984474865664
    print('Six-face strictness PASS')
    proved.setkeys(s.k)
    assert len(data['plane']) == 52
    s.addplane(data['plane'], sd=False)
    assert len(data['pair']) == 1
    pair19.support(s, data['pair'])
    assert len(s.rows) == len(s.tags) == END
    cuts = [START, 161043, 161483, 161896, FIRST, 165400, 165452, END]
    counts = [sum(dot(row, z) < 0 for row in s.rows[i:j]) for i, j in zip(cuts, cuts[1:])]
    assert counts == [72, 19, 350, 2037, 33, 15, 0]
    print('Indexed exclusions by family', counts)
    cubes = s.rows[START:161043] + s.rows[FIRST:165400]
    assert len(set(tuple(sorted(r.items())) for r in cubes)) == 341
    assert len(s.k) == 46052 and len(s.eq) == 10570
    return s

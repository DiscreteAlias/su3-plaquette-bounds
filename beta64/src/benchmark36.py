"""Exact primal assignment for the 170833-inequality comparison list."""
from fractions import Fraction as Q
import cone36
from graph19 import read
from newbase import t, delta

COUNT = 170833


def dot(r, x):
    return sum(a*x[j] for j, a in r.items())


def linear(s, x):
    assert len(s.eq) == 10570 and len(s.rows) == COUNT
    assert len(x) == len(s.k) == 46052 and all(type(v) is int and v >= 0 for v in x)
    unit = x[s.one]
    assert unit > 0 and dot(s.onevec, x) == unit
    assert all(dot(r, x) == 0 for r in s.eq)
    tight = 0
    for i, row in enumerate(s.rows):
        val = dot(row, x)
        assert val >= 0, ('failed primal comparison', i, s.tags[i])
        tight += int(val == 0)
    y = Q(x[s.y], unit)
    return tight, y, t[0]+delta[0]*y


def price(keys, groups):
    row, leaves = cone36.projected(keys, groups)
    assert cone36.projected_again(keys, groups) == row
    return row, leaves


def previous(s):
    from follow35 import rounded, GRID
    x, trial = read('feasible35'), read('search35')
    tight, y, upper = linear(s, x)
    assert min(x) > 0 and tight == 460
    assert y == Q(245781427069818306196102185, 618970019642690137449562112)
    assert Q('0.50248153281359') < upper < Q('0.50248153281360')
    assert upper-Q('0.50248147720298') < Q('0.000000055611')
    unit = x[s.one]
    assert max(abs(u*2**100-v*unit) for u, v in zip(x, trial))*10**14 < 4281*unit*2**100
    assert cone36.representation(s.k, x, unit, 0, read('even36')) > Q(7, 10**7)
    groups = read('continuous36')
    row, leaves = price(s.k, groups)
    assert leaves == [1, 51]
    for a, denom in [(x, unit), (rounded(trial), GRID)]:
        assert -dot(row, a) > Q(525873, 10**9)*denom*max(map(abs, row.values()))

    # A negative matrix at z=0 must never be accepted as a price.
    invalid = [[[0]*2 for _ in range(2)] for _ in range(5)]
    invalid[0][0][0] = -1
    invalid[2][0][0] = 2
    try:
        cone36.validate(invalid, 2)
    except AssertionError:
        pass
    else:
        raise AssertionError('Accepted a matrix polynomial with a negative midpoint')
    print('Earlier LP feasible with all 170833 rows, score below 0.50248153281360 PASS')
    print('Continuous exclusion at radius 0.000525873 PASS', flush=True)

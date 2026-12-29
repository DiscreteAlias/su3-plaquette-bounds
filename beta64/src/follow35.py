"""A reproducible input for the next search, separate from the lower certificate."""
from fractions import Fraction as Q
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("Enable assertions.")
if __name__ == '__main__':
    sys.path.insert(0, str(Path(__file__).resolve().parent))

from graph19 import read
import boundary35
import delete35
import paired35
import proved

BINARY = 2**100
GRID = 10**14


def rounded(raw):
    assert len(raw) == 46052 and all(type(v) is int for v in raw)
    assert max(map(abs, raw)) < 3*BINARY
    # Preserve the signed binary64 output. Only the diagnostic copy is clipped.
    assert all(Q(float(Q(v, BINARY))) == Q(v, BINARY) for v in raw)
    assert any(v % 2 for v in raw)
    assert sum(v < 0 for v in raw) == 5 and min(raw)*10**12 > -BINARY
    assert raw[2889] == BINARY and raw[2888] == 503360362638987920688470294528
    x = [max(0, round(Q(v*GRID, BINARY))) for v in raw]
    assert x[2888:2890] == [39708131132377, GRID]
    return x


def positive(matrix):
    # Strict positivity of every Schur pivot is enough, including the last.
    while matrix:
        pivot = matrix[0][0]
        assert pivot > 0
        matrix = [[a-x[0]*b/pivot for a, b in zip(x[1:], matrix[0][1:])]
                  for x in matrix[1:]]


def check_contact(c, scale, contact, threshold):
    # c is an integer tensor of ordered masses summed over three spectator slots.
    factors = delete35.weight(-1, contact)
    lower = [int((lo*GRID)//1) for lo, hi in factors]
    upper = [int(-((-hi*GRID)//1)) for lo, hi in factors]
    lo, hi = c@lower, c@upper
    assert (lo == lo.T).all() and (hi == hi.T).all() and (hi >= lo).all()
    width = int(max((hi-lo).sum(axis=1)))
    unit = GRID*scale
    assert width*10**12 < unit
    floor = width+threshold*unit
    positive([[Q(int(a))-int(i == j)*floor for j, a in enumerate(row)]
              for i, row in enumerate(lo)])


def check(keys, raw=None):
    x = rounded(read('search35') if raw is None else raw)
    previous = read('trial35')
    for tag, start, end, change in [('cube', 4591, 4735, 15342273087948),
                                    ('vertex', 4735, 6258, 17403845916668)]:
        indices = sorted(j for k, j in keys.items() if k[0] == tag)
        assert indices == list(range(start, end))
        assert sum(abs(x[j]-previous[j]) for j in indices) == change
        assert sum(x[j] for j in indices) == GRID+2

    proved.setkeys(keys)
    c, scale = boundary35.slices(x, GRID)
    check_contact(c, scale, 4, Q(9, 100000))
    check_contact(c, scale, 11, Q(4, 10000))

    v = [0, 1, -1, 4, -4, 0, 0]
    pair = ['III', -1, 4, 11, [6*k for k in v], [-k for k in v]]
    single = ['DIII', -1, -2, v]
    plan = read('plans35')
    assert pair not in plan['paired'] and single not in plan['plane']
    for row, score, norm, radius in [
            (paired35.row(*pair), -19217325967368691557474, 685834686786, Q(28, 100000)),
            (delete35.row(*single), -47839027760195602124541, 960304389879, Q(49, 100000))]:
        assert len(row) == 971 and min(row) >= 4735 and max(row) < 6258
        assert sum(v*x[i] for i, v in row.items()) == score
        assert max(map(abs, row.values())) == norm
        assert score+radius*GRID*norm < 0
    print('Refit trial, two separate positive matrices and one negative joint test PASS',
          flush=True)


if __name__ == '__main__':
    from check_path31 import Quick
    check(Quick().k)

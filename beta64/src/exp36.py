"""Uniform one-face extension, including the exact exponential at every order."""
from fractions import Fraction as Q

if not __debug__:
    raise SystemExit('Enable assertions.')
if __name__ == '__main__':
    from pathlib import Path
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parent))

import cone36
import delete35
from graph19 import read


def check(keys):
    x = read('feasible36')
    unit = x[keys[('old', 'one')]]
    atoms = read('atoms36')
    assert len(atoms) == 2
    delta, poly = cone36.constants()
    locations = set()
    old = read('feasible35')
    old_unit = old[keys[('old', 'one')]]
    assert cone36.representation(keys, old, old_unit, 0, read('even36'),
                                 uniform=True) > Q(7, 10**7)
    for i, bound in enumerate((Q(96, 10**10), Q(14, 10**7))):
        margin = cone36.representation(keys, x, unit, i, atoms[i], uniform=True)
        assert margin > bound
        scale, directions = atoms[i][:2]
        for t, _ in directions:
            z = Q(t, scale)
            locations.add(z)
            # Independent Taylor enclosure at the witness locations.
            arg = delete35.B*(1+3*z)/4
            lo, hi = delete35.exponential(arg)
            p = sum(v*z**j for j, v in enumerate(poly))
            assert 0 < p/(1+delta) <= lo <= hi <= p/(1-delta)
    assert len(locations) == 65
    print('Exact exponential extension PASS at', len(locations), 'distinct locations', flush=True)


if __name__ == '__main__':
    from check_path31 import Quick
    check(Quick().k)

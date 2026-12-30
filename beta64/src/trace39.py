"""Price the complex four-face measure with signed character squares."""
from collections import Counter
from itertools import combinations_with_replacement, product
from pathlib import Path
import sys
import numpy as np

if not __debug__:
    raise SystemExit("Enable assertions.")
if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parent))

import delete35
import proved
from graph19 import read
from benchmark36 import dot


def profiles():
    # 1, X, X^2, w, Y conjugate(Y), Y, XY. The last two are imaginary.
    even = (0, 0, 0, 0, 0, 1, 1)
    def orbit(t):
        i, j, k, l = t
        return tuple(sorted((tuple(sorted((i, j))), tuple(sorted((k, l))))))
    def parity(t):
        return sum(even[i] for i in t) % 2
    pairs = list(combinations_with_replacement(range(7), 2))
    reps = set(combinations_with_replacement(pairs, 2))
    count = Counter(orbit(t) for t in product(range(7), repeat=4))
    assert set(count) == reps and len(reps) == 406 and sum(count.values()) == 2401
    assert Counter(parity(p+q) for p, q in reps) == {0:226, 1:180}
    assert len({orbit(t) for t in product(range(4), repeat=4)}) == 55
    assert sum(10 if parity(p+q) else 18 for p, q in reps) == 5868

    # Independent product check in the six resolved character coordinates.
    one = np.array([1, 0, 0, 0, 0, 0])
    X = np.array([0, 1, 1, 0, 0, 0])
    Y = np.array([0, 1, -1, 0, 0, 0])
    XX = np.array([2, 1, 1, 1, 1, 2])
    YYbar = np.array([2, -1, -1, -1, -1, 2])
    XY = np.array([0, -1, 1, 1, -1, 0])
    expected = np.array([[4*one, 2*(X-Y), 2*(X+Y)],
                         [2*(X+Y), XX+YYbar, XX-YYbar+2*XY],
                         [2*(X-Y), XX-YYbar-2*XY, XX+YYbar]])
    tensor = proved.tensor('T')
    assert np.array_equal(4*tensor[:6], expected.transpose(2, 0, 1))
    assert not np.any(tensor[6])
    # These six polynomials together with the weight span every label.
    from itertools import permutations
    def det(a):
        return sum((-1)**sum(p[i]>p[j] for i in range(6) for j in range(i+1, 6))
                   *int(np.prod([a[i][p[i]] for i in range(6)]))
                   for p in permutations(range(6)))
    assert det([one, X, XX, YYbar, Y, XY]) != 0


def row(plan):
    layout, v = plan
    assert len(layout)==3 and type(v) is list
    assert all(type(x) is int and abs(x)<=10000 for x in v)
    assert max(map(abs, v))>0
    if type(layout[0]) is int:
        assert all(type(i) is int for i in layout)
        return proved.exactrow(tuple(layout), v, scale=10**14)
    code, anchor, contact = layout
    assert type(code) is str and len(code)==4 and set(code)<=set('TD') and 'D' in code
    assert type(anchor) is int and anchor in (-1, 1)
    assert type(contact) is int and -10<contact<20
    return delete35.row(code, anchor, contact, v)


def checks(keys, tag):
    profiles()
    proved.setkeys(keys)
    plans = read('cuts'+tag)
    assert len(plans) == {'prelim39':51, 'joint39':72}[tag]
    rows = [row(p) for p in plans]
    assert len({tuple(sorted(t.items())) for t in rows})==len(rows)
    point = read('point38')
    bad = sum(dot(r, point)<0 for r in rows)
    assert bad == {'prelim39':20, 'joint39':30}[tag]
    print(tag, 'new rows', len(rows), 'negative on the four-face point', bad, flush=True)
    return rows


def append(state):
    assert len(state.rows)==170956
    for tag in ('prelim39', 'joint39'):
        rows = checks(state.k, tag)
        state.rows.extend(rows)
        state.tags.extend([tag]*len(rows))
    assert len(state.rows)==171079
    assert len({tuple(sorted(r.items())) for r in state.rows[-123:]})==123


if __name__ == "__main__":
    from check_path31 import Quick
    k = Quick().k
    for tag in ('prelim39', 'joint39'):
        checks(k, tag)
    print('Complex plane character products and rows PASS')

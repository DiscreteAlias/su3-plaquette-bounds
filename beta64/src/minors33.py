"""Exhaust the distinct two-by-two principal minors of the mark reflection blocks."""
from collections import Counter
from itertools import combinations, combinations_with_replacement
from math import gcd
from graph19 import read
import gram30


def pairs(s):
    # Keep each ordered triple of columns once, sorting the two diagonal indices.
    found = {}
    for tag, n in (('J', 4), ('R', 4), ('seven', 7)):
        for a, b in combinations_with_replacement(range(n), 2):
            m = gram30.columns(s, a, b, tag)
            for i, j in combinations(range(len(m)), 2):
                assert m[i][j] == m[j][i]
                p, u, v = m[i][i], m[i][j], m[j][j]
                if v < p:
                    p, v, i, j = v, p, j, i
                found.setdefault((p, u, v), (tag, a, b, i, j, len(m)))
    assert len(found) == 23316
    return found


def plans(s):
    z = read('witouter32')
    cuts = []
    counts = Counter()
    for (p, u, v), (tag, a, b, i, j, size) in pairs(s).items():
        x, y, w = z[p], z[u], z[v]
        assert min(x, y, w) >= 0
        if y*y <= x*w:
            continue
        counts[tag] += 1
        # Optimize the negative quadratic subject to max(|r|, |t|) = 1.
        if max(x, w) <= y:
            r, t = 1, 1
        elif x >= w:
            r, t = y, x
        else:
            r, t = w, y
        d = gcd(r, t)
        vector = [0]*size
        vector[i], vector[j] = r//d, -t//d
        assert x*r*r + w*t*t < 2*y*r*t
        cuts.append((tag, a, b, vector))
    assert counts == {'J': 613, 'R': 38, 'seven': 179}
    return cuts


def append(s):
    cuts = plans(s)
    start = len(s.rows)
    gram30.append(s, cuts)
    assert len(s.rows) == start + 830

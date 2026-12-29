"""Exact exclusion after eliminating the 144 cube coordinates."""
from collections import Counter
import cube34
import cubeall34
import coherent35


def verify(s, previous, joint, extra_g, coherent, proof):
    """Use the original 242 and 99 cube plans, then the 27 G and 221 coherence prices."""
    masses, factor, nearby, pos, free = proof
    cols = sorted(i for k, i in s.k.items() if k[0] == 'cube')
    assert len(cols) == len(masses) == 144
    assert all(type(x) is int and x > 0 for x in masses)
    assert sum(masses) == 106848000001952838 and factor == 106848
    assert all(type(j) is int and type(x) is int and x > 0 for j, x in nearby)
    values = {j:x*factor for j, x in nearby}
    assert len(values) == len(nearby) == 1167 and values.keys().isdisjoint(cols)
    values.update(zip(cols, masses))
    assert len(previous) == 242 and len(joint) == 99 and len(extra_g) == 27
    assert len(coherent) == 221
    rows = {}
    def dot(r):
        return sum(v*values[j] for j, v in r.items())
    for tag, family, plan in (('base', cube34, previous), ('joint', cubeall34, joint),
                              ('extraG', cube34, extra_g), ('F', coherent35, coherent)):
        for i, rec in enumerate(plan):
            if tag == 'extraG':
                assert rec[0] == 'G'
            r = family.row(s, rec)
            assert r and r.keys() <= set(cols)
            rows[tag, i] = r
            if tag != 'F':
                assert dot(r) > 0
    assert sum(dot(rows['F', i]) < 0 for i in range(len(coherent))) == 207
    assert len(pos) == 35 and len(free) == 42
    assert Counter(tag for (tag, _), t in pos) == {'base': 21, 'extraG': 8, 'F': 6}
    total = Counter()
    for (tag, i), t in pos:
        assert type(i) is int and type(t) is int and t > 0
        for j, v in rows[tag, i].items():
            total[j] += t*v
    for i, t in free:
        assert type(i) is int and i >= 0 and type(t) is int and t
        assert dot(s.eq[i]) == 0
        for j, v in s.eq[i].items():
            total[j] += t*v
    assert max(total[j] for j in cols) < 0
    projected = {j:v for j, v in total.items() if j not in cols and v}
    assert len(projected) == 1167
    keys = list(s.k)
    assert {keys[j][0] for j in projected} == {'wing','shared'}
    assert dot(projected) == -44234498502369677306271794529974407470860206080*factor
    assert -dot(projected)*10**8 > sum(masses)*sum(map(abs, projected.values()))
    return projected

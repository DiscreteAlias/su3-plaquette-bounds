"""Reprice individual translated Cauchy comparisons on the lifted transfers."""
from collections import Counter
from itertools import product
import live31 as live
import pathrp31 as pr
import newbase as nb

SCALE = 10**8


def terms(s, d, i, j, r, side, index):
    assert (i, j) in ((1, 2), (1, 4)) and type(d) is int and 0 <= d < 16
    assert not d & (i | j) and r in (1, 3, 5) and side in (0, 1)
    exterior = pr.rr.P if r == 1 else [(k,) for k in range(4)]
    assert type(index) is int and 0 <= index < len(exterior)
    M, V = pr.outside(s, d | i | j, i, j, r)[side][index]
    Z = Counter()
    for u, v in live.pairs(i, j, r):
        if (u, v)[side] != exterior[index]:
            continue
        for a, b in product(range(16), repeat=2):
            if (a | b) & (i | j):
                continue
            orbit = live.canon(r, d, i, j, a, b, u, v)
            Z[s.k['exchange31', orbit, 0]] += 1
            if a != b:
                Z[s.k['exchange31', orbit, 1]] += 1
    return M, V, Z


def row(s, rec):
    *labels, q = rec
    assert type(q) is int and q > 0
    M, V, Z = terms(s, *labels)
    R = Counter()
    for k in M:
        R[k] += q*q
    for k in V:
        R[k] += SCALE*SCALE
    for k, w in Z.items():
        R[k] -= 2*q*SCALE*w
    return nb.norm(R)


def append(s, plan):
    for rec in plan:
        s.ge("translated33", row(s, rec))

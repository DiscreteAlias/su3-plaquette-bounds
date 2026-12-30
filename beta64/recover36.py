"""Optional reconstruction of a feasible rational point near the archived search."""
import argparse
from fractions import Fraction
import heapq
import json
import math
from pathlib import Path
import sys
import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

if not __debug__:
    raise SystemExit('Enable assertions.')
sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parent / 'src'))
import refit
import benchmark36
from graph19 import read


def build():
    s = refit.replay.reconstruct()
    for fn in (refit.replay.pencils, refit.replay.adjacent, refit.replay.transfers,
               refit.replay.four_paths, refit.challenge33.append, refit.layer34.append,
               refit.layer35.append):
        fn(s)
    refit.bind33.check(s)
    assert len(s.rows) == benchmark36.COUNT
    return s


def matrix(s):
    rows = s.eq+[s.onevec]+s.rows
    ptr = np.cumsum([0]+[len(r) for r in rows])
    values = np.fromiter((w/m for row in rows for m in [max(map(abs, row.values()))]
                          for w in row.values()), float, count=int(ptr[-1]))
    indices = np.fromiter((j for row in rows for j in row), np.int32, count=len(values))
    return sp.csr_matrix((values, indices, ptr), shape=(len(rows), len(s.k)))


def eliminate(equations, n, unit, *, deferred=None):
    """Integer elimination, shortest row first. Never pivot on the unit."""
    if deferred is None:
        deferred = {}
    rows = [r.copy() for r in equations]
    uses = [set() for _ in range(n)]
    for i, r in enumerate(rows):
        for j in r:
            uses[j].add(i)
    todo = [(len(r), i) for i, r in enumerate(rows)]
    heapq.heapify(todo)
    factors = []
    while todo:
        length, i = heapq.heappop(todo)
        a = rows[i]
        if len(a) != length or not a:
            continue
        p = min(a, key=lambda j: (j == unit, j in deferred, deferred.get(j, 0),
                                  len(uses[j]), abs(a[j]), j))
        assert p != unit
        if a[p] < 0:
            a = {j: -v for j, v in a.items()}
        h = a[p]
        rows[i] = {}
        for j in a:
            uses[j].remove(i)
        for k in list(uses[p]):
            row = rows[k]
            w = row[p]
            if h != 1:
                row = {j: v*h for j, v in row.items()}
                rows[k] = row
            for j, v in a.items():
                m = row.get(j, 0)-v*w
                if m:
                    if j not in row:
                        uses[j].add(k)
                    row[j] = m
                else:
                    uses[j].remove(k)
                    del row[j]
            if row:
                g = math.gcd(*row.values())
                if g > 1:
                    rows[k] = {j: v//g for j, v in row.items()}
                heapq.heappush(todo, (len(row), k))
        del a[p]
        factors.append((p, h, a))
    return factors


def substitute(x, factors):
    y = x.copy()
    for p, h, row in reversed(factors):
        z = -sum(v*y[j] for j, v in row.items())
        y[p] = z//h if z % h == 0 else Fraction(z, h)
    common = math.lcm(*(t.denominator for t in y if type(t) != int))
    return [int(t*common) for t in y]


def null_matrix(factors, n, unit, *, fixed=()):
    pivot = {p for p, h, row in factors}
    cols = [j for j in range(n) if j not in pivot and j != unit and j not in fixed]
    rows = [{} for _ in range(n)]
    for i, j in enumerate(cols):
        rows[j][i] = 1.
    for p, h, a in reversed(factors):
        r = {}
        for j, t in a.items():
            v = t/h
            for i, w in rows[j].items():
                r[i] = r.get(i, 0.)-v*w
        rows[p] = {i: w for i, w in r.items() if abs(w) > 1e-12}
    ptr = np.cumsum([0]+[len(v) for v in rows])
    idx = np.fromiter((j for r in rows for j in r), np.int32)
    val = np.fromiter((w for r in rows for w in r.values()), float)
    return cols, sp.csr_matrix((val, idx, ptr), shape=(n, len(cols)))


def basis(s):
    x = read('search35')
    # Empirical tight rows for finding a point only. Do not impose
    # these extra equalities on the lower-bound search.
    ids = [i for i, (r, tag) in enumerate(zip(s.rows, s.tags))
           if (tag == 'capacity' or tag.startswith(('corner32.', 'outer32.')))
           and abs(benchmark36.dot(r, x))*10**16 <= 2**100*max(map(abs, r.values()))]
    pairs = [i for i, tag in enumerate(s.tags) if tag == 'reinsert']
    assert len(pairs) == 40
    for i in pairs[::2]:
        a, b = s.rows[i:i+2]
        assert set(a) == set(b) and all(t+b[j] >= 0 for j, t in a.items())
    factors = eliminate(s.eq+[s.rows[i] for i in ids+pairs[::2]], len(x), s.one)
    cols, N = null_matrix(factors, len(x), s.one)
    return ids+pairs, factors, cols, N


def recover(s, A, x, scale=10**14, floor=0.0005, cutoff=1e-17):
    ids, factors, cols, N = basis(s)
    y = substitute(x, factors)
    unit = y[s.one]
    g = np.array([t/unit for t in y])
    A = A[len(s.eq)+1:]
    vals = A@g
    keep = np.ones(len(vals), bool)
    keep[ids] = False
    active = np.where((vals < cutoff) & keep)[0]
    keep[active] = False
    guard = np.where(g < 1e-13)[0]
    test = np.ones(len(g), bool)
    test[guard] = False
    for iteration in range(40):
        mat = sp.vstack([N[guard], A[active]@N], format='csr')
        u = np.r_[g[guard], vals[active]]
        mat.data[abs(mat.data) < 1e-10] = 0
        mat.eliminate_zeros()
        maxima = abs(mat).max(axis=1).toarray().ravel()
        live = maxima > 0
        M = mat[live]
        pos = np.unique(M.indices)
        M = M[:, pos].tocsr()
        hi = (u[live]*scale-floor)/np.sqrt(maxima[live])
        M = sp.diags(1/np.sqrt(maxima[live]))@M
        res = linprog(np.ones(2*len(pos)), A_ub=sp.hstack([-M, M]), b_ub=hi,
                      method='highs-ds', options={'primal_feasibility_tolerance': 1e-9,
                                                  'dual_feasibility_tolerance': 1e-8})
        if not res.success:
            raise ArithmeticError(res.message)
        v = np.zeros(N.shape[1])
        v[pos] = res.x[:len(pos)]-res.x[len(pos):]
        change = N@v
        off = np.where(((vals+(A@change)/scale) < cutoff) & keep)[0]
        low = np.where(((g+change/scale) < cutoff) & test)[0]
        print('Repair step', iteration, 'added inequalities', len(off), 'variables', len(low))
        if not len(off)+len(low):
            den = 10**10
            raw = [a*scale*den for a in y]
            for j, t in zip(cols, v):
                if t:
                    raw[j] += round(float(t)*den)*unit
            exact = substitute(raw, factors)
            divisor = math.gcd(*exact)
            exact = [z//divisor for z in exact]
            tight, charge, value = benchmark36.linear(s, exact)
            print('Exact point checked', tight, charge, float(value))
            return exact
        active = np.r_[active, off]
        keep[off] = False
        guard = np.r_[guard, low]
        test[low] = False
    raise ArithmeticError('Repair failed to terminate')


def write(path, entries):
    with ZipFile(path, 'x') as archive:
        for k, v in entries.items():
            archive.writestr(ZipInfo(k+'.json'), json.dumps(v, separators=(',', ':')).encode(),
                             compress_type=ZIP_DEFLATED, compresslevel=9)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        raise SystemExit('Choose a new output file')
    state = build()
    point = recover(state, matrix(state), read('search35'))
    write(args.output, {'feasible35': point})

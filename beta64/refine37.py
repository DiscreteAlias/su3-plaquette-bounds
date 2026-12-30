"""Repeat the wider two-face price search or replay the saved numerical prices."""
import argparse
import sys
from pathlib import Path
import numpy as np
from scipy import sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
import price37 as price
import recover36
import solve36
import cone36
import two37
from graph19 import read
from refit import UNIT

BASE = 181404
TRIAL = Path(__file__).resolve().parent/'search'/'wider37.npz'


def numerical_step(A, p, chosen, broad=False):
    """Price a subset of old comparisons and every provisional supporting row."""
    selection = np.arange(A.shape[0]) >= BASE
    selection[chosen] = True
    offset = p.copy()
    offset[selection] = np.maximum(0., offset[selection]-.05)
    offset[:10570] = p[:10570]
    offset[10570] = 0.
    cost = -(A.T@offset)
    cost[2888] += 1.
    if broad:
        # The search uses a positive cost buffer away from the shared vertices.
        d = -(A.T@p)
        d[2888] += 1.
        near = d < 1.e-12
        near[4735:6258] = False
        d[near] = 1.e-12
        cost = d+(A.T@(p-offset))
    cost[2889] = 0.
    m = A[selection]
    keep = np.unique(m.indices)
    idx = np.full(A.shape[1], -1, dtype=int)
    idx[keep] = np.arange(len(keep))
    n = np.count_nonzero(selection[:10571])
    assert n == (10571 if broad else 2398) and selection[10570]
    scale = 1600. if broad else 2000.
    if A.shape[0] == BASE+2:
        scale = 10000.
    low = np.zeros(m.shape[0])
    low[n-1] = scale
    high = low.copy()
    high[n:] = np.inf
    h = solve36.solver(110)
    h.setOptionValue('output_flag', False)
    h.addCols(len(keep), cost[keep]*scale, np.zeros(len(keep)), np.full(len(keep), np.inf),
              0, [], [], [])
    h.addRows(m.shape[0], low, high, m.nnz, m.indptr[:-1],
              np.asarray(idx[m.indices], np.int32), m.data)
    h.setOptionValue('presolve', 'on')
    h.presolve()
    child = solve36.solver(110)
    child.setOptionValue('output_flag', False)
    child.setOptionValue('ipm_optimality_tolerance', 1e-11)
    assert h.getPresolvedLp().num_row_ > 0
    child.passModel(h.getPresolvedLp())
    child.run()
    print('Trial status', child.getModelStatus(), h.postsolve(child.getSolution()))
    raw = offset.copy()
    raw[selection] += np.asarray(h.getSolution().row_dual)/scale
    raw[10571:] = raw[10571:].clip(min=0)
    assert np.isfinite(raw).all()
    return raw[:BASE]


def direction(flat, u):
    """Numerical proposal only. The final proof regenerates its row from scratch."""
    q = u[:180].copy()
    for start, _, n in price.PARTS:
        diag = start+np.cumsum(np.r_[0, np.arange(n, 1, -1)])
        q[diag] += 3.e-11
    col = q@flat
    return sp.csr_matrix(np.r_[np.zeros(4735), col/max(abs(col)), np.zeros(46052-6258)])


def search(s, chosen, broad=False):
    A = recover36.matrix(s)
    maps = price.project(s.k)
    flat = np.vstack([price.flatten(m) for m in maps])
    prior = np.array(read('dualmeasure36'), float)[:BASE]/1.e23
    rows = [cone36.projected(s.k, read('price36'))[0], two37.first(s.k)]
    F = np.zeros((len(rows), A.shape[1]))
    for i, r in enumerate(rows):
        mag = max(map(abs, r.values()))
        for j, val in r.items():
            F[i, j] = val/mag
    D = sp.vstack([A, F], format='csr')
    if broad:
        with np.load(TRIAL, allow_pickle=False) as seed:
            D = sp.vstack([D, direction(flat, seed['u'])], format='csr')
        raw = numerical_step(D, np.r_[prior, np.zeros(3)], chosen, broad=True)
        u, ids = price.refine(A, maps, raw, 3e-6, steps=26)
        return raw[chosen], ids, u
    for k in range(6):
        raw = numerical_step(D, np.r_[prior, np.zeros(D.shape[0]-BASE)], chosen)
        u, ids = price.refine(A, maps, raw, 3e-6, steps=26 if k else 28)
        if k < 5:
            D = sp.vstack([D, direction(flat, u)], format='csr')
    return raw[chosen], ids, u


def refined(state, fresh=False, broad=False):
    trial = TRIAL.with_name('broad37.npz') if broad else TRIAL
    with np.load(trial, allow_pickle=False) as data:
        chosen = data['chosen']
        assert chosen.shape == ((65763,) if broad else (4415,)) and np.all(np.diff(chosen) > 0)
        assert 0 <= chosen[0] and chosen[-1] < BASE
        prices, ids, u = data['prices'], data['ids'], data['u']
    if fresh:
        prices, ids, u = search(state, chosen, broad)
    prior = read('dualmeasure36')[:BASE]
    for i, v in zip(chosen, prices, strict=True):
        prior[i] = round(float(v)*UNIT)
    if broad:
        groups, p = price.fit(state, prior, ids, u, 1.e-11)
        return dict(pricebroad37=groups, dualbroad37=p[:-1]+[0]*4+[p[-1]])
    groups, p = price.fit(state, prior, ids, u, 2.e-11)
    return dict(pricewider37=groups, dualwider37=p[:-1]+[0]*3+[p[-1]])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--search', action='store_true', help='Repeat the numerical price search')
    parser.add_argument('--broad', action='store_true', help='Release 65,763 earlier prices')
    args = parser.parse_args()
    if args.output.exists():
        raise SystemExit('Choose a new output path.')
    recover36.write(args.output, refined(recover36.build(), args.search, args.broad))

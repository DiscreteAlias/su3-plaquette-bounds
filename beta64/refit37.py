"""Fit prices valid on the entire square after the coupled two-face trial."""
import argparse
from pathlib import Path
import sys
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import recover36
import solve37
from price37 import (CX, PARTS, UNIT, fit, flatten, grid, lows, matrices, optimize,
                     project, read, unmatrix)

SEARCH = Path(__file__).resolve().parent/'search'
TRIAL = SEARCH/'trial37.npz'
BASE = 181404


def proposals(trial):
    # Each vector covers only the original linear rows. A multiplier on an
    # atom dictionary or a provisional supporting row cannot be reused here.
    p = solve37.load(trial)[1][:BASE].copy()
    p[10571:] = np.maximum(p[10571:], 0.)
    broad = np.array(read('dualmeasure36')[:BASE], float)/UNIT
    with np.load(SEARCH/'broad37.npz', allow_pickle=False) as data:
        broad[data['chosen']] = data['prices']
    wide = np.array(read('dualwider37')[:BASE], float)/UNIT
    return np.array([p, broad, wide])


def improve(A, maps, options, cycles=42):
    """Optimize two matrix prices, selected vertex prices and mixing ratios."""
    U = options.copy()
    E = A[:, CX]
    pure = (np.diff(E.indptr)>0)&(np.diff(E.indptr)==np.diff(A.indptr))
    ids = np.flatnonzero(pure&(U.max(axis=0)>1.e-7))
    assert 1<=len(ids)<=200 and ids.min()>=10571
    w = U[:, ids].copy()
    U[:, ids] = 0.
    q = (A.T@U.T).T
    scale = q[:, 2888].copy()
    assert scale.min()>0
    r = (U[:, 10570]-q[:, 2889])/scale
    G = r[:, None]-q[:, CX]/scale[:, None]
    # The charge coefficient is normalized before taking convex combinations.
    base = .397095
    b = np.r_[G[0]-base, 1.]
    K = np.vstack([*[flatten(m) for m in maps], E[ids].toarray(),
                   G[0]-G[1:], np.ones(1523)]).T.copy()
    M = np.zeros((1524, K.shape[1]))
    M[:-1] = K
    start = 180+len(ids)
    M[-1, start:-1] = 1.
    u = np.zeros(M.shape[1])
    u[start:-1] = .25/(len(options)-1)
    u[180:start] = np.maximum(w.mean(axis=0), 1.e-8)
    for a, _, n in PARTS:
        u[a:a+n*(n+1)//2] = unmatrix(np.eye(n)[None])*.001
    u[-1] = np.min(b-M@u)-.00015
    sites = [grid(11), grid(11)]
    best, record = -1., None
    for it in range(cycles):
        target = min(12., 10.+it//6)
        series = 10.**np.arange(target-1. if it else 5., target+1)
        u = optimize(b, M, sites, u, series, .001)
        viol = []
        for i, y in enumerate(matrices(u)):
            low = lows(y, 143)
            viol.append(low[0][0])
            sites[i] = np.vstack([sites[i]]+[a for v, a in low if v<0])
        coef = np.r_[1.-u[start:-1].sum(), u[start:-1]]
        floor = base+u[-1]
        print('Iteration', it, 'proposed charge', floor, 'worst eigenvalues', viol)
        if best<floor and min(viol)>-2.e-10:
            record = ids, np.r_[u[:start], u[-1]], coef/scale
            best = floor
        if target==12. and min(viol)>-1.e-12:
            break
        for (a, _, n), v in zip(PARTS, viol):
            u[a:a+n*(n+1)//2] += unmatrix(np.eye(n)[None])*max(0., -v*1.04+1.e-13)
        u[-1] = min(u[-1], np.min(b[:-1]-M[:-1, :-1]@u[:-1])-1.e-11)
    if record is None:
        raise ArithmeticError('No candidate price found')
    return record


def restored(state, trial=TRIAL, fresh=False):
    options = proposals(trial)
    if fresh:
        ids, u, coef = improve(recover36.matrix(state), project(state.k), options)
    else:
        with np.load(SEARCH/'refit37.npz', allow_pickle=False) as data:
            assert data['options'].tolist() == ['trial', 'broad0', 'wide']
            ids, u, coef = data['ids'], data['u'], data['coef']
    total = np.zeros(BASE, dtype=np.longdouble)
    for v, c in zip(options, coef, strict=True):
        total += np.longdouble(c)*v.astype(np.longdouble)
    prior = [round(float(y)*UNIT) for y in total]
    groups, p = fit(state, prior, ids, u, 1.e-11)
    return dict(pricefull37=groups, dualfull37=p[:-1]+[0]*5+[p[-1]])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--trial', type=Path, help='Use another solver archive and repeat the search')
    parser.add_argument('--search', action='store_true', help='Repeat the continuous price search')
    args = parser.parse_args()
    if args.output.exists():
        raise SystemExit('Choose a new output file.')
    result = restored(recover36.build(), args.trial or TRIAL, args.search or args.trial is not None)
    recover36.write(args.output, result)

"""Search for a small rational correction to the full two-face trial."""
from math import gcd
from pathlib import Path
import sys
import numpy as np
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
import recover36
from solve36 import Highs

SCALE = 10**14
SAVED = Path(__file__).resolve().parent/'search'/'correction37.npz'


def solver(presolve):
    h = Highs()
    for key, val in dict(solver='ipm', run_crossover='off', threads=1, output_flag=False,
                         presolve=presolve, ipm_optimality_tolerance=1.e-10,
                         small_matrix_value=1.001e-12).items():
        h.setOptionValue(key, val)
    return h


def correct(A, g, N, cols, ids, scale=SCALE, floor=.001, cutoff=1.e-17):
    """Solve in the sparse coordinates, then reimpose all eliminated relations."""
    B = A[10571:]
    vals = B@g
    keep = np.ones(B.shape[0], bool)
    ids = np.asarray(ids)
    keep[ids] = False
    active = np.where((vals<2.e-15)&keep)[0]
    keep[active] = False
    E = sp.vstack([A[:10570], B[np.r_[ids[:-40], ids[-40::2]]]], format='csr')
    cost = 1.+np.random.default_rng(37).uniform(0, .1, len(g))
    cost[2889] = 0.
    # Minimize a weighted sum of absolute changes. Keep the unit fixed.
    lo = np.r_[np.maximum(floor-g*scale, 0.), np.zeros(len(g))]
    hi = np.r_[np.full(len(g), np.inf), np.clip(g*scale-floor, 0., 1.e5)]
    hi[2889] = hi[len(g)+2889] = 0.
    for it in range(40):
        G = sp.vstack([E, B[active]], format='csr')
        M = sp.hstack([G, -G], format='csr')
        h = solver('on')
        h.addCols(len(lo), np.r_[cost, cost], lo, hi, 0, [], [], [])
        low = np.r_[np.zeros(E.shape[0]), floor-vals[active]*scale]
        high = np.r_[np.zeros(E.shape[0]), np.full(len(active), np.inf)]
        h.addRows(M.shape[0], low, high, M.nnz, M.indptr[:-1], M.indices, M.data)
        h.presolve()
        child = solver('off')
        child.passModel(h.getPresolvedLp())
        child.run()
        print('Trial correction status', child.getModelStatus(), h.postsolve(child.getSolution()))
        u = np.asarray(h.getSolution().col_value)
        assert len(u)==2*len(g) and np.all(np.isfinite(u))
        d = u[:len(g)]-u[len(g):]
        v = d[cols]
        change = N@v
        errors = vals+(B@change)/scale
        off = np.where((errors<cutoff)&keep)[0]
        print('Step', it, 'active', len(active), 'new', len(off), flush=True)
        if min(g+change/scale)<0 or min(errors[active])<0:
            raise ArithmeticError('Insufficient precision in correction')
        if not len(off):
            return v
        active = np.r_[active, off]
        keep[off] = False
    raise ArithmeticError('No correction')


def exact(s, y, factors, cols, v, scale=SCALE):
    # Preserve the dyadic correction exactly before rational substitution.
    ratios = [float(t).as_integer_ratio() for t in v]
    den = max(b for a, b in ratios)
    raw = [a*scale*den for a in y]
    for j, (a, b) in zip(cols, ratios, strict=True):
        if a:
            raw[j] += a*(den//b)*y[s.one]
    x = recover36.substitute(raw, factors)
    d = gcd(*x)
    x = [a//d for a in x]
    tight, charge, value = recover36.benchmark36.linear(s, x)
    print('Exact restoration', tight, charge, float(value))
    return x


def recover(s, start, fresh=False):
    ids, factors, cols, N = recover36.basis(s)
    y = recover36.substitute(start, factors)
    if fresh:
        g = np.array([t/y[s.one] for t in y])
        v = correct(recover36.matrix(s), g, N, cols, ids)
    else:
        with np.load(SAVED, allow_pickle=False) as data:
            assert np.array_equal(cols, data['cols'])
            v = data['v']
    return exact(s, y, factors, cols, v)

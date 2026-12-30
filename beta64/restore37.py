"""Recover a common positive representation from an unrestricted numerical trial."""
import argparse
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import linprog

sys.path.insert(0, str(Path(__file__).resolve().parent))
import recover36
import solve37
import polish36
from price37 import columns
import upper37
import segment37
import correct37
from graph19 import read

def rounded(atoms, scale=10**12):
    loc, V = atoms
    a = np.rint(loc*scale).astype(np.int64)
    b = np.rint(V*scale).astype(np.int64)
    T = columns(a/scale, b/scale).T
    return scale, a, b, T

def support(keys, point, k, atoms):
    scale, z, v, T = rounded(atoms)
    lo, hi = upper37.target(keys, point, k)
    rhs = np.array((lo+hi)/(2*upper37.P), dtype=float)
    rank = len(rhs)
    row = 1./np.maximum(1e-8, abs(rhs))
    col = 1./np.linalg.norm(T*row[:, None], axis=0)
    A = T*row[:, None]*col
    for seed in range(10, 22):
        scale_lp = 1.e4
        cost = 1.+np.random.default_rng(seed).random(len(z))
        res = linprog(cost, A_eq=A, b_eq=rhs*row*scale_lp, method='highs-ds',
                      options=dict(primal_feasibility_tolerance=1e-9, dual_feasibility_tolerance=1e-9))
        if not res.success:
            print('basis search', res.message, flush=True)
            continue
        ids = np.flatnonzero(res.x>0.)
        if len(ids)!=rank:
            continue
        S = T[:, ids]
        w = np.linalg.solve(S, rhs)
        if not w.min()>0:
            continue
        inv = np.linalg.inv(S)
        den = 10**36
        trial = [scale, [[z[j].tolist(), v[j].tolist()] for j in ids], den, [int(t*den) for t in w],
                 [[int(t*den) for t in r] for r in inv]]
        try:
            margin = upper37.positive(keys, point, k, trial)
            print('positive', k, seed, float(margin), min(w), np.linalg.cond(S), flush=True)
            return trial
        except AssertionError:
            print('ill-conditioned', k, seed, min(w), np.linalg.cond(S))
    raise ArithmeticError('No basis certified')

def entries(s, x, atoms, fresh=False):
    den, raw = polish36.dyadic(x)
    start = raw.copy()
    start[s.one] = den
    point = correct37.recover(s, start, fresh)
    proposed = segment37.proposed(s.k, x, atoms)
    ext = [support(s.k, point, k, group) for k, group in enumerate(proposed)]
    other = read('feasible36')
    improved = segment37.blend(point, other, s.one, 1, 40)
    recover36.benchmark36.linear(s, improved)
    weights = [support(s.k, improved, k, group) for k, group in enumerate(proposed)]
    # Preserve the member order of the published witness archive.
    return dict(trial37=[den, raw], point37=point, improved37=improved,
                weights37=weights, atoms37=ext)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--trial', type=Path, help='Try to repair a different trial from scratch')
    parser.add_argument('--search', action='store_true', help='Repeat the sparse correction search')
    args = parser.parse_args()
    if args.output.exists():
        raise SystemExit('Choose a fresh output file.')
    path = args.trial or Path(__file__).resolve().parent/'search'/'trial37.npz'
    x, _, atoms = solve37.load(path)
    result = entries(recover36.build(), x, atoms, args.search or args.trial is not None)
    recover36.write(args.output, result)

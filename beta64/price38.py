"""Rebuild or search for a price using all 113 plane tests and a weighted marginal."""
import argparse
from pathlib import Path
import sys
import numpy as np
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
import recover36
import plane38
import price37
import refit37
from refit import UNIT

SEARCH = Path(__file__).resolve().parent/'search'
BASE = 181404


def extra(rows):
    M = np.zeros((len(rows), 1523))
    for i, r in enumerate(rows):
        scale = max(map(abs, r.values()))
        for j, w in r.items():
            M[i, j-4735] = w/scale
    return sp.hstack([sp.csr_matrix((len(M), 4735)), M,
                      sp.csr_matrix((len(M), 46052-6258))], format='csr')


def mix(options, coef):
    total = np.zeros(options.shape[1], dtype=np.longdouble)
    for v, c in zip(options, coef, strict=True):
        total += np.longdouble(c)*v.astype(np.longdouble)
    return [round(float(y)*UNIT) for y in total]


def restore(state, fresh=False):
    rows = plane38.checks(state.k)
    options = refit37.proposals(refit37.TRIAL)
    # Include all 113 rows in the free subset. Each receives an independent price.
    U = np.column_stack((options, np.full((len(options), len(rows)), 1.1e-7)))
    if fresh:
        A = sp.vstack([recover36.matrix(state), extra(rows)], format='csr')
        ids, u, coef = refit37.improve(A, price37.project(state.k), U)
    else:
        with np.load(SEARCH/'early38.npz', allow_pickle=False) as f:
            ids, u, coef = f['ids'], f['u'], f['coef']
    assert set(range(BASE, BASE+len(rows))).issubset(set(ids))
    state.rows += rows
    state.tags += ['square38']*len(rows)
    groups, p = price37.fit(state, mix(U, coef), ids, u, 1.e-11)
    return dict(priceearly38=groups, dualearly38=p[:BASE]+[0]*6+p[BASE:])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--search', action='store_true')
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path.')
    recover36.write(args.output, restore(recover36.build(), args.search))

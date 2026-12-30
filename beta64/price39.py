"""Rebuild the complex-trace prices or refit them over the recorded directions."""
import argparse
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import linprog

sys.path.insert(0, str(Path(__file__).resolve().parent))
import net38
import price37
import price38
import refit37
import recover36
import refit
import plane38
import trace39
import two37
import solution36
import verify24
import verify27
from graph19 import read
from price37 import CX
from refit import UNIT


def budgets(A, options):
    E = A[:, CX]
    pure = (np.diff(E.indptr)>0) & (np.diff(E.indptr)==np.diff(A.indptr))
    ids = np.flatnonzero(pure & (options.max(axis=0)>1.e-7))
    assert len(ids)==36 and ids.min()>=10571
    u = options.copy()
    u[:, ids] = 0.
    q = (A.T@u.T).T
    scale = q[:, 2888].copy()
    assert scale.min()>0
    r = (u[:, 10570]-q[:, 2889])/scale
    return r[:, None]-q[:, CX]/scale[:, None], scale, ids, E[ids].toarray()


def fit(G, B):
    """Minimize the maximum of the earlier linear prices on the vertex simplex."""
    F = np.c_[np.vstack([.397095-G, B]), np.r_[np.ones(len(G)), np.zeros(len(B))]]
    res = linprog(np.r_[np.zeros(1523), 1000.], -F, np.zeros(len(F)),
                  np.r_[np.ones(1523), 0.][None], [1.], method='highs-ipm',
                  bounds=[(0., None)]*1523+[(None, None)],
                  options={'primal_feasibility_tolerance':2.e-9, 'dual_feasibility_tolerance':2.e-9})
    if not res.success:
        raise ArithmeticError(res.message)
    return np.maximum(0., -res.ineqlin.marginals/1000.)


def construct(s, options, ids, scale, weights):
    k = len(options)
    p = price38.mix(options, weights[:k]/scale)
    for i, w in zip(ids, weights[k:k+len(ids)], strict=True):
        p[i] = round(float(w)*UNIT)
    p.extend(round(float(w)*UNIT) for w in weights[k+len(ids):])
    assert len(p)==10571+len(s.rows)
    q = refit.account(s.eq+[s.onevec]+s.rows, p, 46052)
    margin = -max(q[CX])-20
    for i, val in price37.norm(s).items():
        p[i] -= val*margin
    refit.repair(s, p)
    return p


def restore(s, tag, search):
    options = np.vstack([refit37.proposals(refit37.TRIAL), net38.trial_prices()])
    if tag in ('full39','fine39'):
        # Keep only the old linear multipliers. Never use the support matching prices.
        with np.load(price38.SEARCH/'trial39.npz',allow_pickle=False) as data:
            proposal=data['row'][:181404].copy()
        proposal[10571:]=np.maximum(0.,proposal[10571:])
        options=np.vstack([options,proposal])
    G, scale, ids, E = budgets(recover36.matrix(s), options)
    solution36.append(s)
    two37.append(s)
    plane38.append(s)
    for key in ('prelim39', 'joint39'):
        rows = trace39.checks(s.k, key)
        s.rows.extend(rows)
        s.tags.extend([key]*len(rows))
        if key==tag:
            break
    if tag in ('edge39','full39','fine39'):
        import edge39
        edge39.append(s)
        if tag!='edge39':
            edge39.after_refit(s,tag)
    if search:
        B = np.vstack([E]+[net38.auxrow(r) for r in s.rows[170833:]])
        weights = fit(G, B)
    elif tag in ('full39','fine39'):
        with np.load(price38.SEARCH/(tag+'.npz'),allow_pickle=False) as f:
            weights=f['v']
            assert np.array_equal(ids,f['ids'])
    elif tag=='edge39':
        with np.load(price38.SEARCH/'edge39.npz', allow_pickle=False) as f:
            weights=f['v']
    else:
        with np.load(price38.SEARCH/'prices39.npz', allow_pickle=False) as f:
            weights = f[tag]
            assert np.array_equal(ids, f['ids'])
    p = construct(s, options, ids, scale, weights)
    y = verify24.pair_price(s, tag, p)
    assert y == verify27.pair_weights(s, tag, p)
    if not search:
        assert p == read('dual'+tag)
    return {'dual'+tag:p, 'cuts'+tag:read('cuts'+tag)}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    g = parser.add_mutually_exclusive_group()
    g.add_argument('--first', action='store_true')
    g.add_argument('--edge', action='store_true')
    g.add_argument('--full', action='store_true')
    g.add_argument('--fine', action='store_true')
    parser.add_argument('--search', action='store_true')
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Choose a new output.')
    tag = ('prelim39' if args.first else 'edge39' if args.edge else
           'full39' if args.full else 'fine39' if args.fine else 'joint39')
    recover36.write(args.output, restore(recover36.build(), tag, args.search))

"""Numerical improvement of an upper point along a feasible line."""
from pathlib import Path
import sys
import numpy as np
from scipy.linalg import cho_factor, cho_solve

sys.path.insert(0, str(Path(__file__).resolve().parent))
import recover36
from price37 import asmatrix, unmatrix, grid, values
import upper37


def targets(keys, point, sector):
    a, b = upper37.target(keys, point, sector)
    return np.array((a+b)/(2*upper37.P), dtype=float)


def generate(b, c, atoms, size=25, stop=10, verbose=False):
    """Maximize interpolation toward c using positive blocks on a set of pairs."""
    loc, V = atoms
    n = V.shape[1]
    i, j = np.triu_indices(n)
    sites = np.unique(np.vstack([np.sort(loc, axis=1), grid(size)]), axis=0)
    mass = np.zeros((n, n))
    mass[i, j] = b[:len(i)]
    mass[j, i] = b[:len(i)]
    basis = np.linalg.cholesky(mass)
    P = np.linalg.inv(basis)
    F = values(sites)
    L = np.linalg.cholesky(F.T@F)
    F = np.linalg.solve(L, F.T).T
    FF = (F[:, :, None]*F[:, None, :]).reshape(len(F), -1)
    # In the numerical dual, pairwise matrices must be PSD on this support.

    def convert(b):
        Y = np.zeros((10, n, n))
        Y[:, i, j] = b.reshape(10, -1)
        Y[:, j, i] = Y[:, i, j]
        y = (P@Y@P.T)[:, i, j]
        return np.linalg.solve(L, y).ravel()

    b, c = convert(b), convert(c)
    d = np.r_[b-c, 1.]
    objective = np.r_[b, 1.]
    v = np.zeros_like(d)
    v[:-1] = unmatrix(L[0, :, None, None]*np.eye(n)[None, :, :])
    v[-1] = max(2., 2.-d@v)

    def obj(v, t, deriv=True):
        r = d@v-1.
        s = v[-1]
        if r<=0 or s<=0:
            return np.inf
        Z = (F@asmatrix(v[:-1], n).reshape(10, -1)).reshape(-1, n, n)
        try:
            LL = np.linalg.cholesky(Z)
        except np.linalg.LinAlgError:
            return np.inf
        f = t*(objective@v)-np.log(r)-np.log(s)-2*np.log(LL.diagonal(axis1=1, axis2=2)).sum()
        if not deriv:
            return f
        a = np.linalg.inv(LL)
        R = a.transpose(0, 2, 1)@a
        R = (R+R.transpose(0, 2, 1))*.5
        g = t*objective-d/r
        g[-1] -= 1./s
        g[:-1] -= (F.T@R[:, i, j]).ravel()
        h = np.outer(d/r, d/r)
        h[-1, -1] += 1./s**2
        N = R[:, i[:, None], i]*R[:, j[:, None], j]+R[:, i[:, None], j]*R[:, j[:, None], i]
        D = (FF.T@N.reshape(len(F), -1)).reshape(10, 10, len(i), len(i))
        h[:-1, :-1] += .5*D.transpose(0, 2, 1, 3).reshape(len(b), len(b))
        return f, g, h, Z

    result = []
    for k in range(3, stop+1):
        t = 10.**k
        for it in range(40):
            f, g, h, Z = obj(v, t)
            scale = 1./np.sqrt(h.diagonal())
            h *= scale[None, :]*scale[:, None]
            for a in (0., 1.e-14, 1.e-11, 1.e-8):
                try:
                    dx = scale*cho_solve(cho_factor(h+a*np.eye(len(h))), scale*g)
                    break
                except np.linalg.LinAlgError:
                    continue
            dec = dx@g
            if dec<1.e-6:
                break
            rate = 1.
            while rate>1.e-12 and obj(v-rate*dx, t, False)>f-.05*rate*dec:
                rate *= .5
            if rate<=1.e-12:
                break
            v -= rate*dx
        if verbose:
            print('newton', n, k, it, objective@v, dec, flush=True)
        if k in (stop, stop-2):
            val, U = np.linalg.eigh(Z)
            # Approximate primal blocks are inverse multiples of dual slacks.
            take = min(len(val)*n, len(b)*4)
            which, idx = np.unravel_index(np.argsort(val.ravel())[:take], val.shape)
            vec = U[which, :, idx]@basis.T
            result.append((sites[which], vec/np.max(abs(vec), axis=1)[:, None]))
    return [np.vstack(group) for group in zip(atoms, *result, strict=True)]


def blend(a, b, unit, p, q):
    """Return (1-p/q)*a + p/q*b in integral homogeneous coordinates."""
    from math import gcd
    assert 0<=p<=q and q>0
    x = [(q-p)*b[unit]*u+p*a[unit]*v for u, v in zip(a, b, strict=True)]
    r = gcd(*x)
    return [u//r for u in x]

def proposed(keys, x, atoms):
    """Generate directions for interpolation from the archived floating solution."""
    from graph19 import read
    old = read('feasible36')
    point = [0]*46052
    point[4735:6258] = [int(t*1.e20) for t in x[4735:6258]]
    point[2889] = sum(point)
    result = []
    for i, group in enumerate(atoms):
        b = targets(keys, point, i)
        c = targets(keys, old, i)
        z = generate(b, c, group, size=49 if i else 29, stop=8)
        if i:
            extra = generate(b, c, group, size=65, stop=10)
            z = [np.vstack([a, w[len(group[0]):]]) for a, w in zip(z, extra, strict=True)]
        result.append(z)
    return result

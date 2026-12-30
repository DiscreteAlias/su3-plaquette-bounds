"""An additional one-face test using the imaginary part of the trace."""
from fractions import Fraction as Q
from pathlib import Path
import sys
import numpy as np

if not __debug__:
    raise SystemExit('Enable assertions.')
if __name__ == '__main__':
    sys.path.insert(0, str(Path(__file__).resolve().parent))
import proved
from benchmark36 import dot
from graph19 import read

P = (0, 10, -10, 50, -50, 0, 0)
R = (0, 0, 0, -6, 6, 0, 0)
S = (2, -10, -10, -25, -25, -5, -40)


def vector():
    return [c for p, r, s in zip(P, R, S, strict=True) for c in (p, r+s, r-s)]


def direct(x, unit):
    """Evaluate both diagonal terms and the sum of the cross terms separately."""
    ix, sizes = proved.baseidx()
    assert all(96%int(t)==0 for t in sizes[:-1])
    w = [a*(96//int(b)) for a, b in zip(x[4735:6258], sizes[:-1], strict=True)]+[0]
    table = np.array(w, dtype=object)[ix].reshape(7, 7, 7, -1).sum(axis=-1)
    assert table.sum()==96*unit
    # Basis 1, 3, bar3, 6, bar6, 8. No unresolved term is needed.
    one = (1, 0, 0, 0, 0, 0)
    X = (0, 1, 1, 0, 0, 0)
    Y = (0, 1, -1, 0, 0, 0)
    XX = (2, 1, 1, 1, 1, 2)
    XY = (0, -1, 1, 1, -1, 0)
    YYbar = (2, -1, -1, -1, -1, 2)
    def bracket(a, b, c):
        return [sum(a[i]*b[j]*c[k]*int(table[i, j, k])
                    for i in range(7) for j in range(7)) for k in range(6)]
    def interval(*terms):
        lo = hi = Q(0)
        for alpha, col in zip(proved.alphas(), zip(*terms, strict=True), strict=True):
            a, b = alpha
            v = Q(sum(col), 96*unit*50**2)
            lo += v/(b if v>0 else a)
            hi += v/(a if v>0 else b)
        return lo, hi
    A = interval(bracket(P, P, one), bracket(P, R, X), bracket(R, P, X), bracket(R, R, XX))
    C = interval(bracket(S, S, YYbar))
    B = interval(bracket(S, P, Y), bracket([-v for v in P], S, Y),
                 bracket(S, R, XY), bracket([-v for v in R], S, XY))
    return A, B, C


def check(keys):
    proved.setkeys(keys)
    assert all(P[i]==-P[j] and R[i]==-R[j] and S[i]==S[j]
               for i, j in enumerate(proved.bar))
    assert max(map(abs, vector()))==50
    x = read('point38')
    unit = x[keys['old', 'one']]
    assert min(x)>0 and sum(x[4735:6258])==unit
    A, B, C = direct(x, unit)
    assert A[0]>0 and C[0]>0 and B[1]<0
    ratio = B[1]**2/(4*A[1]*C[1])
    value = A[1]+B[1]+C[1]
    row = proved.exactrow((1, 3, 0), vector(), scale=10**18)
    assert len(row)==1521 and min(row.values())<0<max(row.values())
    upper = Q(dot(row, x), unit*10**18)
    radius = Q(-2*dot(row, x), unit*(max(row.values())-min(row.values())))
    print('phase', len(row), *[float(y) for y in (A[1], B[1], C[1], value, upper, ratio, radius)])
    assert ratio>Q('1.57353') and radius>Q('0.00095564')
    assert value<Q('-0.00045302') and upper<Q('-0.00045302')
    assert abs(value-upper)<Q(1, 10**17)
    print('Imaginary trace test excludes the four-face point PASS', flush=True)


if __name__ == '__main__':
    from check_path31 import Quick
    check(Quick().k)

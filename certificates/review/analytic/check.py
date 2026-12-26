"""Finite orientation, color and exact coefficient checks for the analytic note."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import factorial, prod


def geometry():
    # A spatial sign is the direction in a side face with time as second axis.
    # Cube axes are x, r, tau in that order. A face is represented by
    # normal index, normal endpoint, and its sign on the two remaining axes.
    def boundary(axis, end):
        return (-1)**axis * (2 * end - 1)

    for L in (4, 6, 8):
        layers = [0, 1, L//2, L//2 + 1]
        assert len(set(layers)) == 4
        assert all((1-s) % L == t for s, t in ((0,1), (1,0),
                                              (L//2,L//2+1),
                                              (L//2+1,L//2)))
        # Transverse locations (r, z) and signs on x,tau.
        sites = [(0,0,1), (1,0,-1),
                 (0,1,-1), (-1,0,-1), (0,-1,-1),
                 (1,1,1), (2,0,1), (1,-1,1)]
        loc = {(r%L,z%L): sign for r,z,sign in sites}
        assert len(loc) == 8
        assert all(loc[((1-r)%L,z)] == -sg for (r,z),sg in loc.items())
        assert loc[0,0] == boundary(1,0)
        assert loc[1,0] == boundary(1,1)
    # Test three midpoint reflections and x <-> tau. On every face the
    # transported orientation must equal minus the new outward orientation.
    for perm, signs in [((0,1,2),tuple(1-2*int(i==ax) for i in range(3)))
                        for ax in range(3)] + [((2,1,0),(1,1,1))]:
        for axis, end in product(range(3),range(2)):
            u,v = [i for i in range(3) if i != axis]
            target_end = end if signs[axis] > 0 else 1-end
            flip = -1 if perm[u] > perm[v] else 1
            assert boundary(axis,end)*signs[u]*signs[v]*flip == -boundary(perm[axis],target_end)
        assert signs[0]*signs[2]*(1 if perm[0] < perm[2] else -1) == -signs[1]
    print("Orientation generators, transverse positions and torus seams pass.")


def tensor(rep, dual=False):
    """Tensor by 3, or by its dual via the index swap."""
    p,q = rep[::-1] if dual else rep
    for r,s in ((p+1,q),(p-1,q+1),(p,q-1)):
        if min(r,s) >= 0:
            yield (s,r) if dual else (r,s)


def dim(rep):
    p,q = rep
    return (p+1)*(q+1)*(p+q+2)//2


def coefficients(N=60):
    # Whole Taylor degrees. Multiplicity of each R is <= 6^n.
    layer = Counter({(0,0): 1})
    num = Counter()
    for n in range(N+1):
        assert sum(dim(rep)*m for rep,m in layer.items()) == 6**n
        assert all(p+q <= n for p,q in layer)
        nxt = Counter()
        for rep,m in layer.items():
            num[rep] += m*(factorial(N)//factorial(n))
            for sign in (False,True):
                out = list(tensor(rep, sign))
                assert len(out) == len(set(out))
                assert sum(dim(s) for s in out) == 3*dim(rep)
                for s in out:
                    nxt[s] += m
        layer = nxt
    tail = Q(6**(N+1),N+1)/(1-Q(6,N+2))  # same N! scaling as num
    assert all(num[p,q] == num[q,p] for p,q in num)
    tlo = Q(num[1,0],3*(num[0,0]+tail))
    thi = Q(num[1,0]+tail,3*num[0,0])
    assert Q(".422531739649") < tlo < thi < Q(".422531739650")
    print("t is strictly between .422531739649 and .422531739650.")

    def gain(rep, paired=False):
        ratios = [sum(num[s] for s in tensor(rep, dual))/(num[rep]+tail)
                  for dual in (False,True)]
        return (sum(ratios)/2 if paired else ratios[0])/(3*thi)-1

    # For outputs +, multiply the upper cap by the dual trace.
    bounds = {(1,0):(".2965948",".3634087"),(0,1):(".4302226",".3634087"),
              (2,0):(".5943384",".7603161"),(0,2):(".9262937",".7603161"),
              (1,1):(".7063459",".7063459")}
    for rep, row in bounds.items():
        assert all(gain(rep,paired) > Q(row[paired]) for paired in (False,True))
        print("strict gain lower bounds",rep,*row)
    for paired, f, h in [(False,Q(".2965948"),Q(".5943384")),
                         (True,Q(".3634087"),Q(".7063459"))]:
        F = min(gain((1,0),paired),gain((0,1),paired))
        H = min(gain((d-j,j),paired) for d in range(2,12) for j in range(d+1))
        print("class gains through degree 11, paired =",paired, float(F), float(H))
        assert F > f and H > h
        higher = Q("1.0873686" if paired else ".8833221")
        assert all(gain((d-j,j),paired) > higher
                   for d in range(3,12) for j in range(d+1))
        print("strict gain lower bound for degree at least three",higher)
        C = 3*thi*(1+higher)
        if paired:
            assert Q(12,2) > C
        else:
            assert 2 < C < 3
            for k in range(3):
                w = Q((12-k)*(11-k),prod(range(k+1,k+5)))
                assert w*(k+4-C) > C-k
    print("Low degrees and all inequalities for the tail pass.")


def stronger_examples():
    # The homogeneous event tables in the review have p=O=1.
    # g_F=0, g_H=1. Check two comparisons to the full scalar family.
    assert Q(2,3)-Q(1,4)-Q(1,8) == Q(7,24) > Q(1,4)
    s = Q(1,10)
    R = Q(1,200)
    delta = 9*R
    cost = (R+delta*s)**2/(4*R)
    a = (R+delta)*s/(1+R+delta)-cost
    assert s < Q(1,4) and a > 0
    print("Examples pass. Second strengthened bound =",a)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    geometry()
    coefficients()
    stronger_examples()

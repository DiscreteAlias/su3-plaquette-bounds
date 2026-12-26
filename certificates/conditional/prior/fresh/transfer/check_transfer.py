"""Independent exact checks for the beta-six transfer and signed square rows.

Run with Python 3.10+ and assertions enabled. With the optional source argument
the checker also compares against the supplied code, without writing to it.
"""
from collections import Counter, defaultdict
from contextlib import redirect_stdout
from fractions import Fraction as F
from io import StringIO
from itertools import permutations, product
from math import factorial, gcd, lcm
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")
sys.dont_write_bytecode = True


def floor_decimal(x, places=18):
    n = x * 10**places // 1
    return f"{n // 10**places}.{n % 10**places:0{places}d}"


def common_prefix(pair, places=18):
    x, y = map(lambda q: floor_decimal(q, places), pair)
    assert x == y
    return x


def characters():
    """Weyl alternant in two Laurent variables, no highest-weight walk."""
    basis = [(p, q) for p in range(4) for q in range(4 - p)]
    A, B = dict.fromkeys(basis, F()), dict.fromkeys(basis, F())
    # x^a y^b z^c becomes x^(a-c) y^(b-c) for xyz=1.
    layer = {(a-c, b-c): (-1)**((a<b) + (b<c) + (a<c))
             for a, b, c in permutations((2, 1, 0))}
    six = ((1, 0), (0, 1), (-1, -1), (-1, 0), (0, -1), (1, 1))
    for n in range(81):
        for p, q in basis:
            m = layer.get((p + q + 2, q + 1), 0)
            assert m >= 0 and (n >= p + q or not m)
            A[p, q] += F(m, factorial(n))
            B[p, q] += F(m*n, factorial(n))
        if n == 60:
            at60 = (A.copy(), B.copy())
        if n != 80:
            t = defaultdict(int)
            for (a, b), val in layer.items():
                for x, y in six:
                    t[a+x, b+y] += val
            layer = {k: v for k, v in t.items() if v}
    # For both absolute majorants beyond n=80, successive ratios are < 1/10.
    ea = F(10, 9) * F(6**81, factorial(81))
    eb = 81 * ea
    nu = {k: (B[k]/(A[k]+ea), (B[k]+eb)/A[k]) for k in basis}
    for p, q in basis:
        assert nu[p, q] == nu[q, p]
        if p >= q:
            print(f"nu({p},{q})", common_prefix(nu[p, q]))
    z, f = (0, 0), (1, 0)
    assert nu[z][1] < nu[f][0] and nu[f][1] < 4
    assert all(nu[k][0] > nu[f][1] for k in basis if sum(k) >= 2)
    t = (A[f]/(3*(A[z]+ea)), (A[f]+ea)/(3*A[z]))
    delta = ((nu[f][0]-nu[z][1])/6, (nu[f][1]-nu[z][0])/6)
    w = tuple(18*v**6 for v in t)
    rho = (delta[0]/t[1], delta[1]/t[0])
    target = tuple(4*v for v in w)
    goal = tuple(x + y*a for x, y, a in zip(t, delta, target))
    for name, pair in zip(("t", "delta", "w", "rho", "y*", "u*"),
                          (t, delta, w, rho, target, goal)):
        print(name, common_prefix(pair))
    assert F("0.409721282008") < target[0] < target[1] < F("0.409721282009")
    assert common_prefix(goal, 12) == "0.485445154978"
    return (t, delta, w, rho), at60


def scalar(intervals):
    t, delta, w, rho = intervals
    # Independent directed decimal enclosures, unrelated to the source tails.
    wl, rl = map(lambda x: F(common_prefix(x, 20)), (w, rho))
    wh, rh = wl + F(1, 10**20), rl + F(1, 10**20)
    assert 0 < wl < w[0] < w[1] < wh and 0 < rl < rho[0] < rho[1] < rh
    # Coefficients in p,s,o,a,h3,f,D order, with s=4S and o=2O.
    k, u, v, ell = F(92,125), F(61,50), F(149,100), F(132,125)
    cp, cd = wl*ell*(2-ell), 2*ell*wl*rl
    q = (0, F(1,4), F(1,2), F(1,2), F(3,4), 1, 0)
    C = (0, -k/4, k*k/(8*(1-k)), 0, 0, 0, 1)
    R = ((u-1)**2/u, (u+v-2*u*v)/(4*u*v), 1/(2*v), 0, 0, 0, v-u)
    sq = (-cp, 0, 0, 0, 0, 1, -cd)
    mark = (-4*cp, q[1], q[2], q[3], q[4]+3*ell**2*wh, 1, -4*cd)
    price = [F(i, 10**12) for i in (95764949049, 231328929205, 400704582501, 402969666794)]
    assert min(price) > 0
    coefs = [a-sum(x*y for x, y in zip(price, row))
             for a, *row in zip(q, C, R, sq, mark)]
    vertices = coefs[:6] + [coefs[0]+coefs[6]]
    vals = [floor_decimal(x, 14) for x in vertices]
    lo = min(vertices)
    ulo = t[0] + delta[0]*lo
    print("vertex floors", *vals)
    print("short proof", floor_decimal(lo), floor_decimal(ulo))
    assert lo > F("0.1963257507036") and ulo > F("0.45267790")
    # Exact all-parameter separation witness.
    p,s,o,a,h,f,D = [F(x,1000) for x in (438,438,75,0,0,49,54)]
    S, O = s/4, o/2
    assert p+s+o+a+h+f == 1 and 0 < D < p and S*S <= p*O
    assert (s+2*o+2*a+3*h+4*f)/4 == 4*f == F(49,250) < lo
    A, B = (p-D)*(p+S), D*(S+O)
    gap = (p+S)**2 - A - B
    assert gap <= 0 or gap*gap <= 4*A*B
    assert wh*(p + rh*D)**2 < p*f
    test = D - k*S + k*k*O/(4*(1-k))
    assert test == -F(5057,687500)
    print("control q", 4*f, "C", test)
    return vals


def geometry():
    """Check the smallest wrap cases and the face-mass bookkeeping."""
    for L in (4,6,8):
        for i in range(L):
            assert len({i, (i+1)%L, (i+L//2)%L, (i+L//2+1)%L}) == 4
        for axis in range(3):
            origin = (0,0,0)
            def shift(v, d, sign):
                return tuple((x+sign*(a==d))%L for a,x in enumerate(v))
            I = []
            for d, sign in product(range(3), (-1,1)):
                if d == axis:
                    continue
                tip = shift(origin,d,sign)
                foot = origin if sign > 0 else tip
                I.append({(tip,axis), (foot,d), (shift(foot,axis,1),d)})
            assert len(set.union(*I)) == 12 and (origin,axis) not in set.union(*I)
    # A monomial is indexed by the ordered counts of active faces on two
    # opposite pairs, up to their exchange. The third opposite pair is VV.
    def face(A,B):
        poly = Counter()
        for a,b,c,d in product(*[range(2) if x=="*" else (int(x),) for x in A+B]):
            poly[tuple(sorted((a+b,c+d)))] += 1
        return poly
    p, S, O = (face(a,"**") for a in ("00","01","11"))
    # D fixes both remaining sides vacant and selects one cap as active.
    D = face("00","1*")
    assert p == {(0,0):1,(0,1):2,(0,2):1}
    assert S == {(0,1):1,(1,1):2,(1,2):1}
    assert O == {(0,2):1,(1,2):2,(2,2):1}
    assert D == {(0,1):1,(0,2):1}
    assert face("0*","**") == p+S and face("**","**") == p+S+S+O
    assert face("00","0*") + D == p
    assert face("**","0*") == p+S and face("**","1*") == S+O
    # Shared-link indices in the two normalized real trace expansions.
    shared = set(product((-1,1),range(3),range(3)))
    for rev1, rev2 in product((False,True),repeat=2):
        def index(s,i,j,rev):
            return (-s,i,j) if rev else (s,j,i)
        pairs = [(index(*r,rev1), index(*r,rev2)) for r in shared]
        assert len(pairs) == 18
        assert {a for a,b in pairs} == {b for a,b in pairs} == shared
    print("geometry, face expansions, and 18 paired trace indices passed")


L, U, RHO = map(F, ("0.102430320502", "0.102430320503", "0.363408767955"))


def coefficients(intervals):
    _, _, w, rho = intervals
    assert L < w[0] < w[1] < U and 0 < RHO < rho[0]
    # Each triple is a lower bound x*p + y*S - z*O on D.
    lower = [(0,0,0)]
    for i in (250,500,625,700,736,750,800,875,920,970):
        lower.append((0,F(i,1000),F(i*i,4000*(1000-i))))
    for i,j in ((122,149),(119,165),(110,150),(110,200),(130,190)):
        assert j > i > 0
        lower.append((-F((i-100)**2,i*(j-i)), F(100*(2*i*j-100*i-100*j),i*j*(j-i)),
                      F(10000,j*(j-i))))
    for m in (1000,1030,1056,1090,1150,1250,1400):
        d = F(m,1000)
        assert 0 < d <= 2
        for x,y,z in lower:
            cp = -L*d*(2-d+2*RHO*x)
            cs = -2*L*d*RHO*y
            co = 2*L*d*RHO*z
            yield (cp,cs,co,1,0,0)
            yield (4*cp,4*cs,4*co,0,1,F(12,18)*U*d*d)


def events(compress):
    """Construct the incidence map from ordered events including k."""
    inverse = (0,2,1,4,3,5,6)
    keys, groups = {}, [[] for _ in range(6)]
    for state in product(range(7),range(7),range(7),range(7),range(4)):
        e,c,a,b,k = state
        if compress:
            original = e,c,tuple(sorted((a,b))),k
            dual = inverse[e],inverse[c],tuple(sorted((inverse[a],inverse[b]))),k
            key = min(original,dual)
        else:
            key = state
        idx = keys.setdefault(key, len(keys))
        active = {i for i,x in enumerate(state[:4]) if x}
        incidence = [not active, active == {3}, active == {2,3},
                     set(state[:4]) in ({1},{2}), e in (1,2),
                     e == 0 and set(state[1:4]) in ({1},{2})]
        for members, flag in zip(groups,incidence):
            if flag:
                members.append(idx)
    assert len(keys) == (2888 if compress else 9604)
    assert list(map(len,groups)) == [4,24,144,8,2744,8]
    return keys, groups


def integer_row(weights, groups):
    den = lcm(*(a.denominator for a in weights))
    row = defaultdict(int)
    for w, members in zip(weights, groups):
        if w:
            x = int(den*w)
            for j in members:
                row[j] += x
    div = gcd(*row.values())
    assert div > 0
    return {i:v//div for i,v in row.items() if v}


def check_rows(intervals, module=None):
    coeff = list(coefficients(intervals))
    assert len(coeff) == len(set(coeff)) == 224
    for compress in (False, True):
        keys, groups = events(compress)
        def mu(e,c,a,b,k):
            if not compress:
                return keys[e,c,a,b,k]
            conj = (0,2,1,4,3,5,6)
            return keys[min((x,y,(min(u,v),max(u,v)),k)
                            for x,y,u,v in ((e,c,a,b),(conj[e],conj[c],conj[a],conj[b])))]
        generated = iter(module.rows(mu)) if module else None
        unique = set()
        for j, weights in enumerate(coeff):
            row = integer_row(weights, groups)
            assert gcd(*row.values()) == 1
            unique.add(tuple(sorted(row.items())))
            if generated is not None:
                actual = next(generated)
                assert all(type(x) == int for x in actual.values())
                assert actual == row, (compress,j)
        assert len(unique) == 224
        if generated is not None:
            assert next(generated, None) is None
        print(len(keys), "columns,", len(unique), "distinct primitive rows",
              "matched code" if module else "constructed")


def compare(folder, intervals, at60, values):
    """Only this part imports the supplied modules."""
    sys.path.insert(0, str(folder.resolve()))
    with redirect_stdout(StringIO()):
        import cube
        import linkrows
    for mod in (cube,linkrows):
        assert Path(mod.__file__).resolve().parent == folder.resolve()
    assert at60 == (dict(cube.a),dict(cube.b))
    for (a,b), (x,y) in zip(intervals, ((cube.tlo,cube.thi),(cube.dlo,cube.dhi),
                                        (cube.wl,cube.wh),(cube.rl,cube.rh))):
        assert x < a < b < y
    assert cube.A == F(6**61,factorial(61))*F(62,56)
    assert cube.B == F(6**61,factorial(61))*F(61*61,55)
    assert [floor_decimal(x,14) for x in cube.mins] == values
    assert cube.qlo > F("0.1963257507036") and cube.ulo > F("0.45267790")
    assert (linkrows.L,linkrows.U,linkrows.R) == (L,U,RHO)
    print("source order-60 sums, tails, enclosures, and vertex floors matched")
    return linkrows


if __name__ == "__main__":
    if len(sys.argv) > 2:
        raise SystemExit("usage: python3 -B check_transfer.py [path/to/next]")
    geometry()
    bounds, coefficients60 = characters()
    floors = scalar(bounds)
    reference = compare(Path(sys.argv[1]), bounds, coefficients60, floors) if len(sys.argv)==2 else None
    check_rows(bounds, reference)
    print("PASS")

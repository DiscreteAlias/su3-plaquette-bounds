"""Check the two beta-six marginal projections and the mixed reflection inequalities."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import product, combinations_with_replacement as multisets
from math import factorial as fac, ceil, floor, prod
from pathlib import Path
import hashlib, json, sys

if not __debug__:
    raise RuntimeError("Run without -O")
BUNDLE = Path(__file__).resolve().parent / 'data'
POINT = 'point15z-prefix.json'
DIGEST = {
    POINT: '3bd21b44016ebfcd0a2ce0010e8d3602ed80cddaf067467daded22ad19dd1cb5',
    'repair.json': 'c8503bc8800683681843147747163db7f19ad38640c03c13d9680f3c70cc7d65',
    'directions.json': 'b0e9e7da44965700cfcb96b82387f317d0d77465085ef710402a77df789da350',
}
Z = range(7)
BAR = (0, 2, 1, 4, 3, 5, 6)
Q, S = 10**24, 10**11
OUT = list(product(Z, repeat=2)) + [(a,b,c) for a in range(3) for b,c in multisets(range(3),2)]


def read(base, name):
    data = (base / name).read_bytes()
    assert hashlib.sha256(data).hexdigest() == DIGEST[name]
    return json.loads(data)


def dot(a,b):
    return sum(i*j for i,j in zip(a,b,strict=True))


# Schur-Weyl expansion of tr(U)^n. SU(3) restriction discards determinant powers.
@cache
def tableaux(n):
    t = {}
    for c in range(n//3+1):
        for b in range(c,(n-c)//2+1):
            a = n-b-c
            d, rem = divmod(fac(n)*(a-b+1)*(b-c+1)*(a-c+2),fac(a+2)*fac(b+1)*fac(c))
            assert rem == 0
            t[a-b,b-c] = d
    assert sum(v*(p+1)*(q+1)*(p+q+2) for (p,q),v in t.items()) == 2*3**n
    return t


@cache
def moment(i,j):
    """Haar moment of tr(U)^i conjugate(tr(U))^j."""
    if (i-j)%3:
        return 0
    if i > j:
        return moment(j,i)
    return sum(w*tableaux(j)[k] for k,w in tableaux(i).items())


# (power of trace, power of conjugate trace, coefficient)
CHAR = (((0,0,1),),((1,0,1),),((0,1,1),),((2,0,1),(0,1,-1)),
        ((0,2,1),(1,0,-1)),((1,1,1),(0,0,-1)))


def bracket(n):
    """Bounds on inverse character coefficients at beta=6, including alpha_0=1."""
    c = [0]*6
    for i in range(n+1):
        for j in range(n+1-i):
            w = fac(n)//(fac(i)*fac(j))
            for k,poly in enumerate(CHAR):
                # Integrate the conjugate character times tr^i conjugate(tr)^j.
                m = sum(v*moment(i+q,j+p) for p,q,v in poly)
                assert 0 <= m <= 3**(i+j)
                c[k] += w*m
    assert min(c)>0 and c[1]==c[2] and c[3]==c[4]
    # At degree ell each irrep appears at most 6^ell times.
    err = F(6**(n+1)*(n+2),(n+1)*(n-4))
    return [(F(1),F(1))] + [(c[0]/(a+err),(c[0]+err)/a) for a in c[1:]]


@cache
def possible(w):
    if w.count(6)>=2:
        return True                      # inherited relaxation keeps this entire sector
    if 6 in w:
        return sum((0,1,1,2,2,2,0)[k] for k in w)>=3  # highest weight of the product
    multiplicity = sum(moment(sum(p),sum(q))*prod(v)
                       for p,q,v in (zip(*terms) for terms in product(*(CHAR[k] for k in w))))
    assert multiplicity>=0
    return multiplicity>0


def key(w):
    def compress(t):
        return tuple(sorted(tuple(sorted(t[i:i+2])) for i in (0,2,4)))
    return min(compress(w),compress(tuple(BAR[j] for j in w)))


def cls(i):
    return (i>0)+(i>2)


def inherited_votes(representative):
    """Vertex side of ANG and EN in adjacent/src/extend.py, scaled to 48."""
    votes = Counter()
    for i,p in enumerate(representative):
        other = representative[:i]+representative[i+1:]
        counts = sorted(sum(a!=0 for a in pair) for pair in other)
        for a in p:
            votes[cls(a),*counts] += 8
            for q in other:
                for b in q:
                    # Translate the old incoming second label back to outgoing.
                    for e,leg in ((a,BAR[b]),(BAR[a],b)):
                        votes[e,BAR[leg]] += 1
    return [votes[e] for e in OUT]


def initialize():
    orbits = defaultdict(list)
    for w in product(Z,repeat=6):
        if possible(tuple(sorted(w))):
            orbits[key(w)].append(w)
    assert len(orbits)==1523 and sum(map(len,orbits.values()))==85963
    A = []
    for rep in sorted(orbits):
        words = orbits[rep]
        assert 96%len(words)==0
        m = Counter()
        for a,b,c,d,e,f in words:
            m[a,c] += 1
            m[cls(a),*sorted(((c>0)+(d>0),(e>0)+(f>0)))] += 1
        col = [48*m[k]//len(words) for k in OUT]
        assert all(col[j]*len(words)==48*m[o] for j,o in enumerate(OUT))
        assert col==inherited_votes(rep) and sum(col[:49])==sum(col[49:])==48
        A.append(col)
    return [orbits[k] for k in sorted(orbits)],A


def old_point(x,A):
    assert len(x)==6258 and all(type(i)==int for i in x)
    # Each square coordinate is the mass of ONE ordered outcome.
    square, projections = {}, Counter()
    for e,c,a,b,k in product(Z,Z,Z,Z,range(4)):
        code = min((h[e],h[c],*sorted((h[a],h[b])),k) for h in (Z,BAR))
        j = square.setdefault(code,len(square))
        projections[e,BAR[b]] += 48*x[j]
    assert len(square)==2888
    norm = x[len(square)+1]
    # y, one, floor, 84 slacks, 12 old fields, 330 counts, 140 histograms.
    start = len(square)+3+84+12+330+140
    assert start==3457
    # All ordered binary wing configurations, quotient by D4 and leg exchange.
    wings = defaultdict(list)
    for w in product(list(product((0,1),repeat=3)),repeat=4):
        code = min(tuple((c,a,b) if s==0 else (c,b,a)
                         for c,a,b in (w[(t+i*r)%4] for i in range(4)))
                   for t,r,s in product(range(4),(1,-1),(0,1)))
        wings[code].append(w)
    assert len(wings)==378
    for a in range(3):
        for rep in sorted(wings):
            mass = x[start]
            start += 1
            words = wings[rep]
            assert 48%len(words)==0
            for w in words:
                counts = sorted(w[i][2]+w[i+2][2] for i in (0,1))
                projections[a,*counts] += mass*(48//len(words))
    start += 144                         # cube orbits
    assert start==4735
    z = x[start:start+len(A)]
    assert min(x[:start+len(z)])>=0 and sum(z)==norm>0
    assert all(dot(row,z)==projections[o] for row,o in zip(zip(*A),OUT,strict=True))
    assert sum(projections[o] for o in OUT[:49])==sum(projections[o] for o in OUT[49:])==48*norm
    # Failure of conjugating the second corner label must be detectable.
    assert projections[1,1]!=projections[1,2]
    print('PASS 67 maps on all columns and independent square / wing data. N =',norm)
    print('Raw y (unused) =',F(x[2888],norm))
    return z


# For each T face, pairs of row/column monomials yielding each irrep.
# Compute them by multiplying the three possible trace monomials. The product
# is decomposed using the irreducible characters in CHAR and Haar orthogonality.
def pairs():
    options = [[] for _ in Z]
    for a,b in product(range(3),repeat=2):
        p = int(a==1)+int(b==2)
        q = int(a==2)+int(b==1)
        for k,poly in enumerate(CHAR):
            r = sum(v*moment(p+j,q+i) for i,j,v in poly)
            assert r in (0,1)
            if r:
                options[k].append((a,b))
    assert list(map(len,options))==[3,3,3,1,1,2,0]
    return options


PAIR = pairs()


@cache
def terms(labels):
    out = [(0,0)]
    for k in labels:
        out = [(3*a+i,3*b+j) for a,b in out for i,j in PAIR[k]]
    return out


def layout(code):
    m,n,h = code
    chars = list('T'*m+'I'*n+'V'*(4-m-n))
    if h:
        j = 3 if (m,n)==(1,2) else 2
        chars[1],chars[j] = chars[j],chars[1]
    return ''.join(chars)


def integer_rows(orbits,g,pattern,inverse):
    """Outer upper and inner lower necessary / sufficient rows for one direction."""
    m = pattern.count('T')
    size = 3**m
    assert len(g)==7*size and all(type(t)==int for t in g) and 0<max(map(abs,g))<=10**4
    @cache
    def contraction(a,b,labels):
        return sum(g[a*size+i]*g[BAR[b]*size+j] for i,j in terms(labels))
    @cache
    def rounded(factors):
        return (floor(Q*prod(inverse[k][0] for k in factors)),
                ceil(Q*prod(inverse[k][1] for k in factors)))
    active = tuple(i+2 for i,a in enumerate(pattern) if a=='T')
    vacuum = tuple(i+2 for i,a in enumerate(pattern) if a=='V')
    lower,upper = [],[]
    for words in orbits:
        weight = Counter()
        for w in words:
            if any(w[i] for i in vacuum):
                continue
            labels = tuple(w[i] for i in active)
            if 6 in labels:
                continue
            factors = tuple(sorted(min(i,BAR[i]) for i in labels if i))
            weight[factors] += contraction(w[0],w[1],labels)
        lo = hi = 0
        for k,v in weight.items():
            l,h = rounded(k)
            lo += v*(l if v>0 else h)
            hi += v*(h if v>0 else l)
        den = Q*len(words)*max(map(abs,g))**2
        lower.append((S*lo)//den)
        upper.append(-((-S*hi)//den))
        assert lower[-1]<=upper[-1]<=lower[-1]+1
    return lower,upper


def prices(A,z,D,gamma,tests,outer,sign=1):
    # Direct bound by maximizing a normalized price plus eight penalized tests.
    price = [dot(a,gamma) for a in A]
    mu = [test[2] for test in tests]
    C = [S*t+sign*48*dot(v,mu) for t,v in zip(price,zip(*outer),strict=True)]
    bound = F(S*dot(price,z)-max(C)*sum(z),96*sum(z)*S*D)
    return bound, max(C), C.index(max(C))


def setup(base):
    T,A = initialize()
    z = old_point(read(base,POINT),A)
    D,gamma,tests = read(base,'repair.json')
    assert D==10**12 and len(gamma)==67 and all(type(u)==int and abs(u)<=D for u in gamma)
    assert len(tests)==8 and all(type(mu)==int and mu>=0 for code,g,mu in tests)
    assert Counter(layout(t[0]) for t in tests)=={'TIII':7,'TIIV':1}
    inverse = bracket(60)
    tight = bracket(74)
    assert all(a<=c<=d<=b for (a,b),(c,d) in zip(inverse,tight))
    print('Inverse alpha, labels 1, 3, 5:',*[float(inverse[k][0]) for k in (1,3,5)])
    inner,outer = [],[]
    for code,g,mu in tests:
        l,h = integer_rows(T,g,layout(code),inverse)
        inner.append(l)
        outer.append(h)
    assert [i+1 for i,r in enumerate(outer) if dot(r,z)<0]==[1,2,4,5,6,8]
    assert all(dot(inner[i],z)>0 for i in (2,6))
    print('Upper rows at 15z:',*[float(F(dot(r,z),S*sum(z))) for r in outer])
    bound,maximum,index = prices(A,z,D,gamma,tests,outer)
    print('Maximum C, column (zero-based):',maximum,index)
    print('Certified TV sum >=',bound,'~',float(bound))
    assert bound>F('0.0553193022434560')
    assert min(row[0] for row in inner)>=0     # the eight tests admit the all-vacuum atom
    assert prices(A,z,D,gamma,tests,outer,-1)[0]<0
    wrong = outer.copy()
    k = next(i for i,t in enumerate(tests) if t[0]==[1,2,0])
    wrong[k] = integer_rows(T,tests[k][1],'TVII',inverse)[1]
    altered = prices(A,z,D,gamma,tests,wrong)[0]
    assert altered<F('0.008')
    print('TV floor after moving V opposite T:',float(altered))
    return T,A,z,inner,outer,bound,inverse


def gram_tests(base,T,z,inverse,trial):
    pure = ('VVVV','IVVV','IIVV','IVIV','IIIV','IIII')
    word = {w:mass*(96//len(words)) for mass,words in zip(z,T,strict=True) for w in words}
    for pattern in pure:
        G = [[0]*7 for _ in Z]
        for w,u in word.items():
            if all(p=='I' or j==0 for p,j in zip(pattern,w[2:])):
                G[w[0]][BAR[w[1]]] += u
        assert all(G[i][j]==G[j][i] for i,j in product(Z,repeat=2))
        # Fraction-free elimination, each pivot is the next leading minor.
        last = 1
        for k in Z:
            pivot = G[k][k]
            assert pivot>0
            for i,j in product(range(k+1,7),repeat=2):
                G[i][j],r = divmod(pivot*G[i][j]-G[i][k]*G[k][j],last)
                assert r==0
            last = pivot
    failures = read(base,'directions.json')
    codes = [layout(t) for t,g in failures]
    def orbit(p):
        return sorted((tuple(sorted(p[:2])),tuple(sorted(p[2:]))))
    reps = {tuple(orbit(p)) for p in product('TIV',repeat=4)}
    assert len(reps)==len(codes)+len(pure)==21
    assert {tuple(orbit(p)) for p in codes+list(pure)}==reps
    assert all('T' in p for p in codes)
    # The 30-atom point violates a pure Gram minor with all plane factors I.
    g = Counter()
    for words,t in zip(T,trial,strict=True):
        for w in words:
            g[w[0],BAR[w[1]]] += t*(96//len(words))
    assert g[1,1]*g[2,2] < g[1,2]**2 and g[1,2]==g[2,1]
    print('30-atom point fails pure IIII. Minor entries:',g[1,1],g[1,2],g[2,2])
    gaps, extra = [], []
    for (code,g),pattern in zip(failures,codes,strict=True):
        l,h = integer_rows(T,g,pattern,inverse)
        gaps.append(-F(dot(h,z),S*sum(z)))
        extra.append(F(dot(l,trial),S*sum(trial)))
    assert min(gaps)>F('0.00000147')
    assert min(extra)>F('0.00030')
    print('30-atom point lower slacks for 15 additional tests:',*[float(t) for t in extra])
    print('PASS 6 pure positive definite, 15 mixed negative. Smallest gap =',float(min(gaps)))
    # All tuple masses share the positive denominator 96*sum(z), canceled in ratios.
    def P(*t):
        return word[tuple(t)+(0,)*(6-len(t))]
    def ratios(k):
        a,b = inverse[1][k],inverse[5][1-k]
        d = P(5,5)+2*b*P(5,5,5)+b*b*P(5,5,5,0,5)
        yield (a*P(1,5,2))**2 / ((P(1,2)+b*P(1,2,5))*P(5,5))
        yield (a*a*P(5,5,2,0,1))**2 / (P(5,5)*d)
        for j in (1,3,5):
            y = inverse[j][k]**2
            u,o = P(j,0,BAR[j]),P(j,BAR[j])
            yield 4*y*u*u/(o*(P()+y*(o+2*u)))
    for l,h,target in zip(ratios(0),ratios(1),
            ('538.23764','1789476.85','0.184578','0.000516','156.064'),strict=True):
        acc = F(1,2*10**len(target.split('.')[-1]))
        assert F(target)-acc < l <= h < F(target)+acc
        print('Ratio bracket checks rounding to',target)


def upper_certificate(T,A,z,inner,lower):
    data = json.loads((BUNDLE / 'upper.json').read_text())
    w = [0]*len(T)
    for i,n in data:
        assert type(i)==type(n)==int and 0<=i<len(T) and w[i]==0 and n>0
        w[i] = n
    assert len(data)==30
    legs = [abs(F(dot(a,w),sum(w))-F(dot(a,z),sum(z))) for a in zip(*A)]
    upper = sum(legs)/96
    slack = min(F(dot(r,w),S*sum(w)) for r in inner)
    assert slack>0 and 0<=upper-lower<F('2.8e-11') and upper<F('0.0553193022712921')
    print('PASS inner rows on 30-atom point. Least normalized slack =',float(slack))
    print('TV components:',float(sum(legs[:49])/96),float(sum(legs[49:])/96))
    print('TV sum upper bound =',upper,'~',float(upper),'width =',float(upper-lower))
    return w


if __name__=='__main__':
    base = BUNDLE
    T,A,z,inner,outer,bound,inverse = setup(base)
    trial = upper_certificate(T,A,z,inner,bound)
    gram_tests(base,T,z,inverse,trial)
    print('Local TV audit PASS')

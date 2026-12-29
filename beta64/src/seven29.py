"""Signed SU(3) bare trace maps on two squares with one shared edge.

A word is (a,b1,b2,b3,c1,c2,c3) with each path oriented u -> v.
Letter codes 0,1,2,3,4,5 mean 1,3,bar3,6,bar6,8. A face index j is
1 for b, 2 for c. s=+1 means Tr(U_a U_path^*) and -1 its conjugate.
Low inputs have only letters 0,1,2. For individual forward branches,
the three unchanged spectator letters may also use codes 3,4,5.
parents() and lowblocks() always refer to seven low input letters.

A sector is (u,v,b12,b23,c12,c23), each a Dynkin pair. At v we report
the conjugate of the physical label, so both endpoints use the same
real highest-weight convention. At an interior point use dual(i) x j
on incoming and outgoing edges. Multiplicity coordinates run in the
same order as the sectors, last index fastest. Bare entries have no
transfer or t factor. exact and cross encode x as x*abs(x) in Q.
"""
from collections import defaultdict
from fractions import Fraction as F
from functools import cache, reduce
from itertools import product
from math import gcd, prod
from typing import NamedTuple
import numpy as np

dim = (1,3,3,6,6,8)
bar = (0,2,1,4,3,5)
dyn = ((0,0),(1,0),(0,1),(2,0),(0,2),(1,1))
Y = ((),(1,),(-1,),(1,1),(-1,-1),(1,-1))
PATH = {1:(1,2,3),2:(4,5,6)}

def degree(r):
    p,q = r
    return (p+1)*(q+1)*(p+q+2)//2


@cache
def out(s,i):
    if i not in (0,1,2) or s not in (-1,1):
        raise ValueError((s,i))
    if not i:
        return (1 if s==1 else 2,)
    return (bar[i],2+i) if (s==1)==(i==1) else (0,5)

def outputs(w,j,s):
    """All word outputs, including those zero in some vertex sectors."""
    path = PATH[j]
    return product(*(out(s,x) if not h else out(-s,x) if h in path else (x,)
                     for h,x in enumerate(w)))

def vertices(w):
    a,b,d,e,c,g,h = w
    return ((a,b,c),(a,e,h),(-b,d),(-d,e),(-c,g),(-g,h))

# A sparse vector is a dict of integer amplitudes on colour tuples.
# Negative labels denote actual dual spaces in the same physical basis.
@cache
def _atoms(i):
    i = abs(i)
    if not i:
        return ({():1},)
    if i<=2:
        return tuple({(k,):1} for k in range(3))
    if i<=4:
        return tuple({(k,l):1,(l,k):1} for k in range(3) for l in range(k,3))
    return (tuple({(k,l):1} for k in range(3) for l in range(3) if k!=l)
            + tuple({(k,k):1,(k+1,k+1):-1} for k in (0,1)))

def _primitive(z):
    g = gcd(*z.values())
    if not g:
        return {}
    if z[min(i for i in z if z[i])]<0:
        g = -g
    return {k:a//g for k,a in z.items() if a}

def _eliminate(z,b,x,y):
    a = {k:x*v for k,v in z.items()}
    for k,v in b.items():
        a[k] = a.get(k,0)-y*v
    return {k:v for k,v in a.items() if v}

def _dot(x,y):
    return sum(a*y.get(k,0) for k,a in x.items())

def _raise(z,signs):
    t = defaultdict(int)
    for colors,v in z.items():
        for k,(a,e) in enumerate(zip(colors,signs)):
            # E_{h,h+1} is E on 3 and -E.T on bar3.
            h = a-(e>0)
            if h in (0,1):
                t[(h,)+colors[:k]+(a-e,)+colors[k+1:]] += e*v
    return {k:a for k,a in t.items() if a}

def _highest(vectors,signs):
    # Column elimination tracks each image under (E_12,E_23) and its
    # preimage together. Zero residuals give the full highest subspace.
    pivots = {}
    orth = []
    for z in vectors:
        r = _raise(z,signs)
        while r:
            k = min(r)
            if k not in pivots:
                pivots[k] = (r,z)
                break
            t,u = pivots[k]
            z = _eliminate(z,u,t[k],r[k])
            r = _eliminate(r,t,t[k],r[k])
        else:
            z = _primitive(z)
            for u in orth:
                a = _dot(z,u)
                if a:
                    z = _primitive(_eliminate(z,u,_dot(u,u),a))
            assert z and not _raise(z,signs)
            orth.append(z)
    return tuple(orth)

@cache
def basis(legs):
    """Dynkin pair -> orthogonal integer highest vectors. Do not mutate."""
    signs = sum((tuple((1 if i>=0 else -1)*e for e in Y[abs(i)])
                 for i in legs),())
    buckets = defaultdict(list)
    for factors in product(*(_atoms(i) for i in legs)):
        colors = sum((next(iter(u)) for u in factors),())
        n = [0,0,0]
        for a,e in zip(colors,signs):
            n[a] += e
        if not (n[0]>=n[1]>=n[2]):
            continue
        z = {sum((i for i,x in t),()):prod(x for i,x in t)
             for t in product(*(u.items() for u in factors))}
        buckets[(n[0]-n[1],n[1]-n[2])].append(z)
    rows = {}
    for r,vs in sorted(buckets.items()):
        b = _highest(vs,signs)
        if b:
            rows[r] = b
    assert sum(degree(r)*len(b) for r,b in rows.items())==prod(dim[abs(i)] for i in legs)
    return rows

@cache
def lengths(legs,r):
    return tuple(_dot(v,v) for v in basis(legs).get(r,()))

def sectors(w):
    return product(*(basis(t) for t in vertices(w)))

def common(*words):
    """All sectors appearing in every supplied word, independent of map rank."""
    return product(*(sorted(set.intersection(*(set(basis(t)) for t in col)))
                     for col in zip(*(vertices(w) for w in words))))

def mult(w,eta):
    return prod(len(basis(t).get(r,())) for t,r in zip(vertices(w),eta))


def _z(i,A):
    # Squared denominator of one raw coisometry.
    return 1 if not i else (3,2,2,4,4,9)[A]

@cache
def _leg(s,i,A,k,a):
    """One real coisometry slice, integer numerator, given inserted colour k."""
    if s==0:
        assert i==A
        return ((a,1),)
    if not i:
        return (((k,),1),)
    x, = a
    if not A:
        return (((),1),) if x==k else ()
    if A==5:
        t = (k,x) if s>0 else (x,k)
        if k==x:
            return tuple(((d,d),3*(d==k)-1) for d in range(3))
        return ((t,3),)
    if A>2:
        return (((k,x),1),((x,k),1))
    if k==x:
        return ()
    return (((3-k-x,),1 if (x-k)%3==1 else -1),)

def _apply(t,T,signs,vec):
    z = defaultdict(int)
    for colors,c in vec.items():
        p = 0
        legs = []
        for i,A,s in zip(t,T,signs):
            q = p+len(Y[abs(i)])
            legs.append((s,abs(i),abs(A),colors[p:q]))
            p = q
        assert p==len(colors)
        for k in range(3):
            for row in product(*(_leg(s,i,A,k,a) for s,i,A,a in legs)):
                z[sum((f for f,b in row),())] += c*prod(b for f,b in row)
    return {k:a for k,a in z.items() if a}

def _combine(a,b):
    return tuple(x*y for x in a for y in b)

def _kron(a,b):
    return tuple(_combine(x,y) for x in a for y in b)

class Reduced(NamedTuple):
    """Real map sqrt(scale) diag(dst)^(-1/2) raw diag(src)^(-1/2)."""
    raw: tuple
    dst: tuple
    src: tuple
    scale: F = F(1)

    def signed(self):
        w = self.scale
        return np.array([[w*(x*abs(x))/(i*j) for j,x in zip(self.src,row)]
                         for i,row in zip(self.dst,self.raw)],dtype=object).reshape(
                             len(self.dst),len(self.src))

    def numeric(self):
        A = np.asarray(self.raw,dtype=float).reshape(len(self.dst),len(self.src))
        return A * np.sqrt(float(self.scale) / np.outer(np.asarray(self.dst,float),np.asarray(self.src,float)))

    def adjoint(self):
        return Reduced(tuple(zip(*self.raw)) if self.dst else ((),)*len(self.src),
                       self.src,self.dst,self.scale)

    def then(self,B):
        """Exact composition B @ self, allowing rectangular maps and rank loss."""
        assert self.dst == B.src
        cols = self.adjoint().raw
        m = tuple(tuple(sum((F(x*y,d) for x,y,d in zip(row,col,self.dst)),F(0))
                        for col in cols) for row in B.raw)
        return Reduced(m,B.dst,self.src,self.scale*B.scale)

    def nonzero(self):
        return any(any(row) for row in self.raw)

@cache
def local(t,T,signs,r):
    """Unnormalised integer contraction on a vertex, with signed legs t,T.

    Signs are given on the path, prior to dualising a leg. Zeros pass
    spectator colours unchanged. Edge coisometry denominators are
    accounted for separately by edge_scale() in the whole map.
    """
    b = lengths(t,r)
    d = lengths(T,r)
    if not any(signs):
        assert t==T
        return Reduced(tuple(tuple(x if h==k else 0 for k in range(len(b)))
                             for h,x in enumerate(b)),b,b)
    assert sum(bool(s) for s in signs)==2
    cols = []
    for v in basis(t).get(r,()):
        y = _apply(t,T,signs,v)
        col = tuple(_dot(g,y) for g in basis(T).get(r,()))
        assert sum(F(x*x,n) for x,n in zip(col,d))==_dot(y,y)
        cols.append(col)
    raw = tuple(zip(*cols)) if b else ((),)*len(d)
    return Reduced(raw,d,b)

@cache
def signs(j,s):
    assert j in PATH and s in (1,-1)
    a,b = ((-s,0) if j==1 else (0,-s))
    return ((s,a,b),)*2+((a,a),)*2+((b,b),)*2

@cache
def _ratio(s,i,A):
    if A not in (out(s,i) if s else (i,)):
        raise ValueError(f"Illegal transition {(s,i,A)}")
    return F(dim[i],dim[A]*_z(i,A)**2) if s else F(1)

def edge_scale(w,j,s,f):
    if len(w)!=7 or len(f)!=7 or min(w)<0 or max(w)>5 or s not in (-1,1):
        raise ValueError((w,f))
    path = PATH[j]
    return prod((_ratio(s if h==0 else -s if h in path else 0,i,A)
                  for h,(i,A) in enumerate(zip(w,f))),start=F(1))

def _tensor(parts,scale):
    dst = reduce(_combine,(a.dst for a in parts),(1,))
    src = reduce(_combine,(a.src for a in parts),(1,))
    if not all(a.nonzero() for a in parts):
        raw = ((0,)*len(src),)*len(dst)
    else:
        raw = reduce(_kron,(a.raw for a in parts),((1,),))
    return Reduced(raw,dst,src,scale)

def _pieces(w,j,s,f,eta):
    if len(eta)!=6:
        raise ValueError(eta)
    return tuple(local(*args) for args in zip(vertices(w),vertices(f),signs(j,s),eta))

def reduced(w,j,s,f,eta):
    """Exact multiplicity map including all edge factors. No transfer scale."""
    scale = edge_scale(w,j,s,f)
    return _tensor(_pieces(w,j,s,f,eta),scale)

def exact(w,j,s,f,eta):
    return reduced(w,j,s,f,eta).signed()

def matrix(w,j,s,f,eta):
    return reduced(w,j,s,f,eta).numeric()

@cache
def _cross_vertex(A,B):
    return B.then(A.adjoint())

def gram(w,j,s,x,k,t,f,eta):
    """T(w -> f)^* T(x -> f) in this sector. No high block materialised."""
    scale = edge_scale(w,j,s,f)*edge_scale(x,k,t,f)
    u,v = _pieces(w,j,s,f,eta),_pieces(x,k,t,f,eta)
    return _tensor(tuple(_cross_vertex(a,b) for a,b in zip(u,v)),scale)


trial = (0,1,2,2,1,0)

def parents(f):
    """All low parents (w,j,s) for this word, before sector selection."""
    if len(f)!=7 or min(f)<0 or max(f)>5:
        raise ValueError(f)
    for j,s in product((1,2),(1,-1)):
        q = (s,)+tuple(-s if k in PATH[j] else 0 for k in range(1,7))
        w = tuple((trial[A]-a)%3 for A,a in zip(f,q))
        if all(A in out(a,i) if a else A==i for a,i,A in zip(q,w,f)):
            yield w,j,s

@cache
def _support(t,T,S):
    return tuple(r for r in basis(t) if local(t,T,S,r).nonzero())

def active(w,j,s,f):
    """Iterate nonzero sectors for the specified branch."""
    edge_scale(w,j,s,f)
    return product(*(_support(*args) for args in zip(vertices(w),vertices(f),signs(j,s))))

def leaves(f):
    """For one output, return eta -> active (w,j,s) triples."""
    rows = defaultdict(list)
    for parent in parents(f):
        for eta in active(*parent,f):
            rows[eta].append(parent)
    return dict(rows)

def maps(w,j,s,eta=None):
    """Iterate (f,sector,Reduced) over nonzero images, optionally in one sector."""
    for f in outputs(w,j,s):
        scale = edge_scale(w,j,s,f)
        if eta is None:
            args = tuple(zip(vertices(w),vertices(f),signs(j,s)))
            for r in product(*(_support(*a) for a in args)):
                yield f,r,_tensor(tuple(local(*a,p) for a,p in zip(args,r)),scale)
        else:
            parts = _pieces(w,j,s,f,eta)
            if all(a.nonzero() for a in parts):
                yield f,eta,_tensor(parts,scale)

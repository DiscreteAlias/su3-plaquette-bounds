"""Joint product of two single-plaquette traces at a common link."""
from patch28 import *
from corners27 import lam,L
from functools import cache
@cache
def weight(q0,q1,q2):
    assert all(type(k)is int and k>=0 for k in (q0,q1,q2)) and q2>0
    t0=t[0];l6=lam(L[3])[0];l8=lam(L[5])[0]
    same=81/(1/(3*t0*q1)+2/(3*l6*q2)) if q1 else Q(0)
    if q0:
        z=max(Q(0),9*q0/(l8*q2)-1)
        opp=(9+z)**2/((1+z)**2/(9*q0)+8/(9*l8*q2))
    else:opp=Q(0)
    return 2*t0**10*(same+opp)
def base(data,d,subset=0):
    # subset=0 uses all pairs. Otherwise this is a specified pair.
    V={}
    for a,b in combinations_with_replacement(range(16),2):
        I=[1<<i for i in range(4)if (1<<i)&a&b&d]
        pairs=[i|j for i,j in combinations(I,2) if not subset or i|j==subset]
        if not pairs:continue
        R=[Counter()for _ in range(4)]
        def add(k,f,m,v):
            j,r=data[f,d^m,a^m,b^m]
            R[k][j]+=r*v
        for f in range(3):
            v=(Q(len(pairs)+8,9) if f else cap(len(I))) if not subset else Q(1)
            add(f,f,0,v)
        for m in pairs:add(3,0,m,1)
        V[a,b]=R
    return V
def merge(V,x):
    out=[Counter()for _ in range(4)]
    assert len(x)==16 and all(type(u)is int and u>=0 for u in x)
    for (a,b),items in V.items():
        k=x[a]*x[b]*(1+(a!=b))
        if k:
            for A,B in zip(out,items):
                for j,v in B.items():A[j]+=k*v
    return out
def row(D,q):
    R=Counter()
    assert len(q)==3
    for k,r in zip([*q,-weight(*q)],D):
        for j,v in r.items():R[j]+=k*v
    return norm(R)
def choices():
    for d in ZSET[1:]:
        yield d,0
        if d.bit_count()>=3:
            for m in range(1,16):
                if m&d==m and m.bit_count()==2:yield d,m
def append_product(s,plan=()):
    data=positions(s);sets={k:base(data,*k)for k in choices()}
    seen=set();start=len(s.rows)
    def emit(r,kind):
        k=tuple(sorted(r.items()))
        if r and k not in seen:
            seen.add(k);s.ge('product28.'+kind,r)
    for (d,m),V in sets.items():
        for a in range(1,16):
            if (a,a) not in V:continue
            D=V[a,a]
            for q in ([1,1,1],[1,1,10],[1,1,100],[0,1,4],[1,0,15],[1,2,40],[1,10,100],[10,1,20]):
                emit(row(D,q),'all' if not m else 'pair')
    for d,m,x,q in plan:
        emit(row(merge(sets[d,m],x),q),'mix')
    print('Products',start,len(s.rows),Counter(s.tags[start:]),flush=True)

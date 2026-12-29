"""Actual transfer entries shared across signed and ordered spectators. See swap31.md."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import sqrt
import rows26 as old
import occupied28 as oc
import newbase as nb
if not __debug__:raise SystemExit("Enable assertions")

tags=['seven','R','J']
scale=10**7
def up(x):return nb.ceil(x,10**17)
def down(x):return nb.floor(x,10**17)
A=(F(1,9),up(1/(3*oc.t[0])))
B=(up(8/(9*oc.eight)),up(2/(3*oc.six)))
high=(down(8*oc.eight/3),down(2*oc.six))
def options(j):
    yield down(3*oc.t[0]**2),F(1)
    for i,u,b,a in old.LOW:
        if i==2-j and u==2*j:
            yield F(a)/(1+F(b)),F(b)/(1+F(b))
Q=[list(options(j))for j in range(2)]
@lru_cache(None)
def sites(m,k,l):
    assert all(type(i)is int and 0<=i<=3 for i in (k,l))and type(m)is int and 0<=m<3
    T=[old.K,old.P,old.G][m]
    def count(g):return g if m==0 else 3-sum(g)if m==1 else g[0]
    return [(g,h)for g,h in product(T,repeat=2)if count(g)==k and count(h)==l]
def cols(s,m,g,h):
    def idx(e,c=1,a=1):return s.k[old.key(tags[m],e,c,a,a,g,h)]
    return idx(2,0,0),idx(1,0,0),idx(0),idx(2),idx(3 if m else 5),idx(3)
def inc(T,P,w):
    for i,v in P.items():T[i]+=v*w
def add(u,x,v,y):
    out=Counter()
    inc(out,u,x);inc(out,v,y)
    return out
@lru_cache(8192)
def forms(cols,rec,merged):
    # rec[j] = low Young, lower-high test, tangent of high square,
    #          high Young, lower-low test.
    assert len(rec)==2 and all(len(v)==5 and all(type(u)is int for u in v)for v in rec)
    p=[];y=[];Z=[];u=[];h=[];z=[];v=[];x=[]
    for j,(a,b,c,d,e) in enumerate(rec):
        assert a>0 and -1<=b<len(Q[j])and c>=0 and d>0 and 0<=e<len(Q[j])
        p.append({cols[j]:1});y.append({cols[j+2]:1});Z.append({cols[j+4]:1})
        u.append(add(p[j],F(a,2*scale),y[j],A[j]*scale/(2*a)))
        if b<0:h.append({cols[j]:high[j]})
        else:
            L,r=Q[j][b]
            h.append(add(p[j],L/r,u[j],-1/r))
        f=F(c,scale)
        z.append(add(h[j],2*f/B[j],p[j],-f*f/B[j]))
    for j,(_,_,_,d,e) in enumerate(rec):
        M=add(Z[j],1,z[1-j],-1)if merged else Z[j]
        v.append(add(p[j],F(d,2*scale),M,B[j]*scale/(2*d)))
        L,r=Q[j][e]
        x.append(add(p[j],L,v[j],-r))
    return u,v,x,h,z,Z

def record(s,m,g,h,x):
    ids=cols(s,m,g,h)
    p0=[max(float(x[i]),1.e-22)for i in ids]
    cand=[];z=[]
    def rnd(a):return max(1,round(a*scale))
    for j in (0,1):
        p,y=p0[j],p0[2+j];t=sqrt(float(A[j])*y/p)
        q,i=max([(float(high[j]),-1)]+[((float(L)-t)/float(b),k)for k,(L,b)in enumerate(Q[j])])
        cand.append([rnd(t),i,rnd(q)])
        z.append(q*q*p/float(B[j]))
    for j in (0,1):
        p,y=p0[j],p0[4+j]
        if m:y-=z[1-j]
        t=max(.25,sqrt(float(B[j])*max(y,0)/p))
        i=max((float(L)-float(b)*t,k)for k,(L,b)in enumerate(Q[j]))[1]
        cand[j].extend([rnd(t),i])
    return cand
def row(s,rec):
    kind,m,n,k,l,j,i,D,E=rec
    assert type(kind)is int and kind in (0,1,2,3)
    assert type(j)is int and j in (0,1)
    assert type(i)is int and i>=0
    def bundle(t,L):
        lab=sites(t,k,l)
        if kind==0:
            assert t>0 and i<len(lab)
            lab=[lab[i]]
        assert len(L)==len(lab)
        return [forms(cols(s,t,g,h),tuple(tuple(u)for u in z),t>0)for (g,h),z in zip(lab,L)]
    X=bundle(m,D);T=Counter()
    if kind==0:
        assert n==m and j==0 and E==[]
        a=X[0]
        inc(T,a[5][0],1);inc(T,a[4][0],-1);inc(T,a[4][1],-1)
        label='joint'
    elif kind==1:
        assert i==0 and n==0 and E==[]
        inc(T,{cols(s,0,k,l)[4+j]:1},1)
        for a in X:inc(T,a[4][j],-1)
        label='reserved'
    else:
        assert i==0
        for a in X:inc(T,a[kind][j],-1)
        for a in bundle(n,E):inc(T,a[kind-2][j],1)
        label=(('swap','alternating'),('octet','sextet'))[kind-2][j]+('.shared' if m!=n else '.local')
    return label,nb.norm({i:nb.ceil(v,10**12)for i,v in T.items()if v})
def append(s,plan):
    for rec in plan:
        tag,r=row(s,rec);assert r
        s.ge('swap31.'+tag,r)
    return len(plan)

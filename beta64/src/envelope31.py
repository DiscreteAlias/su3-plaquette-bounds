"""Cross-conditional Young prices on a common signed transition. See envelope31.md."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
import math
import swap31 as X
import adjacent30 as ad
import newbase as nb
if not __debug__:raise SystemExit('Enable assertions')
S=10**8
PH=(ad.COST[1],ad.COST[3]+ad.COST[5])
MIN=tuple(X.high[j]**2/X.B[j]for j in range(2))

def hull(T):
    H=[]
    for x,y in sorted(set(T)):
        if H and (x==H[-1][0]or y>=H[-1][1]):continue
        while len(H)>=2:
            a,b=H[-2];c,d=H[-1]
            if (c-a)*(y-d)>(d-b)*(x-c):break
            H.pop()
        H.append((x,y))
    return H

def check(prices):
    # Lower convex hull of all choices by taking ordered Minkowski sums.
    H=[(0,0)]
    for rows in prices:
        assert rows and all(len(t)==2 and all(type(i)is int and i>=0 for i in t)for t in rows)
        G=hull(map(tuple,rows))
        H=hull((a+x,b+y)for a,b in H for x,y in G)
    assert min(4*a*b for a,b in H)>=S*S

def sectors(k,d):
    assert type(k)is int and k in range(4)
    assert type(d)is int and (d==-1 or d in range(0,16,2)and d.bit_count()==3-k)
    return [1,3]if d>=0 else [0,1,2,3]

def events(k,d,m):
    if m==3:
        return [(u,a,b)for u in range(0,16,2)if u.bit_count()==3-k and d in (-1,u)
                for a,b in product(range(0,16,2),repeat=2)]
    return [(g,h)for l in range(4)for g,h in X.sites(m,k,l)
            if d<0 or g[0]*2+g[1]*4+g[2]*8==d]

def cells(s,data,k,d,j,t,m):
    # p, y and optional competing populations to subtract.
    for label in events(k,d,m):
        if m<3:
            ids=X.cols(s,m,*label)
            p={ids[j]:2};y={ids[2+2*t+j]:2}
            benefit={ids[1-j]:2*MIN[1-j]} if m and t else {}
        else:
            u,a,b=label
            def field(f,target):
                l,r=data[f,u+target,a+target,b+target];return {l:r}
            p=field(1,0);y=field(2 if t else j,1)
            benefit=Counter()
            if a==b and (t or j):
                X.inc(benefit,field(0,0),PH[t])
                if t:X.inc(benefit,p,MIN[1-j])
        yield p,y,benefit

def upper(s,data,k,d,j,t,plan):
    assert type(t)is int and t in (0,1)
    G=sectors(k,d)
    assert len(plan)==len(G)
    check([A for A,J in plan])
    T=Counter()
    for m,(A,J) in zip(G,plan):
        V=list(cells(s,data,k,d,j,t,m))
        assert len(V)==len(J)
        for (p,y,benefit),u in zip(V,J):
            assert type(u)is int and 0<=u<2*len(A)
            a,b=A[u//2]
            X.inc(T,p,F(a,S)*(X.B if t else X.A)[j])
            X.inc(T,y,F(b,S))
            if u%2:X.inc(T,benefit,-F(b,S))
    return T

def row(s,data,rec):
    k,d,j,kind,m,U,V,D=rec
    G=sectors(k,d)
    assert type(j)is int and j in (0,1)
    assert type(kind)is int and kind in (0,1,2,3)
    assert type(m)is int
    T=Counter()
    if kind in (0,1):
        assert m in G[:-1]and len(D)==len(events(k,d,m))and V==[]
        T=upper(s,data,k,d,j,kind,U)
        for label,v in zip(events(k,d,m),D):
            z=X.forms(X.cols(s,m,*label),tuple(tuple(u)for u in v),m>0)
            X.inc(T,z[2+kind][j],-2)
    else:
        assert D==[]
        if kind==2:
            assert 0<=m<len(X.Q[j])
            L,b=X.Q[j][m]
            T=upper(s,data,k,d,j,0,U)
        else:
            assert m==0 and U==[]
            L,b=X.high[j],1
        X.inc(T,upper(s,data,k,d,j,1,V),b)
        for p,_,_ in cells(s,data,k,d,j,0,3):X.inc(T,p,-L)
    name=('swap','alternating','octet','sextet')[2*(kind%2)+j]
    return name+('.direct' if kind>=2 else '.shared'),nb.norm({i:nb.ceil(v,10**12)for i,v in T.items()if v})

def append(s,plan):
    data=ad.wing.positions(s)
    for rec in plan:
        tag,r=row(s,data,rec);assert r
        s.ge('envelope31.'+tag,r)
    return len(plan)

def proposal(s,x,data,k,d,j,t):
    import numpy as np
    def val(a):return max(0.,sum(float(r)*float(x[i])for i,r in a.items()))
    sets=[]
    for m in sectors(k,d):
        D=list(cells(s,data,k,d,j,t,m))
        p,y,b=np.array([[val(P),val(Y),val(B)]for P,Y,B in D]).T
        subtract=(b>0)&(b<.997*y)
        sets.append((float((X.B if t else X.A)[j])*p,y-b*subtract,subtract))
    # (1/2) integral min(P/t^2,Y) dt. Choose one observation per interval.
    T=np.geomspace(.0008,85.,256)
    a=-np.diff(np.r_[1./T,0.])*.5
    b=np.diff(np.r_[0.,T])*.5
    scores=[]
    for p,y,_ in sets:
        scores.append(np.r_[b[0]*y.sum(),np.minimum(a[:-1,None]*p,b[1:,None]*y).sum(1),a[-1]*p.sum()])
    M=np.argmin(scores,axis=0)
    out=[]
    for m,(p,y,z) in enumerate(sets):
        prefer=np.minimum(a[:-1,None]*p,b[1:,None]*y)==a[:-1,None]*p
        usep=np.vstack([prefer,np.ones((1,len(p)),dtype=bool)])
        usey=np.vstack([np.ones((1,len(p)),dtype=bool),~prefer])
        C=np.ceil(np.stack([((M[1:]==m)*a)@usep,((M[:-1]==m)*b)@usey],axis=1)*S).astype(np.int64)
        H,I=np.unique(C,axis=0,return_inverse=True)
        out.append([H.tolist(),(2*I+z).tolist()])
    # Grid ceiling normally suffices. A single upward tick covers ties.
    try:check([A for A,J in out])
    except AssertionError:
        for A,J in out:
            for r in A:r[0]+=1;r[1]+=1
        check([A for A,J in out])
    return out

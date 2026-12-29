"""Four-path insertion pricing on one common space-time tensor."""
from fractions import Fraction as Q
from itertools import product,combinations
from collections import Counter,defaultdict
from functools import lru_cache
import live31 as live
from conditional30 import ETA
from path31 import patch,nb,ad
BITS=(1,2,4,8)
H=ad.COST[1]
K=10**6
G=10**10
if not __debug__:raise SystemExit('assertions required')

def dot(a,b):return sum(u*v for u,v in zip(a,b,strict=True))
def quadratic(L,k,n):
    # Strict positive pivots also certify positive definiteness of L.
    m=len(k)
    A=[[Q(L[a][b],K)+int(a==b)*n[a] for b in range(m)]+[Q(k[a],K)]for a in range(m)]
    y=Q(0)
    for i in range(m):
        d=A[i][i];assert d>0
        y+=A[i][-1]**2/d
        for j in range(i+1,m):
            e=A[j][i]/d
            for q in range(i+1,m+1):A[j][q]-=e*A[i][q]
    return y

def tensor(rec):
    d,J,X,L,k=rec
    m=len(J)
    assert type(d)is int and 0<=d<16 and m and len(set(J))==len(X)==len(L)==len(k)==m
    assert all(type(i)is int and i in BITS and not d&i for i in J)
    assert all(len(x)==16 and all(type(q)is int and q>=0 and not(q and a&i)for a,q in enumerate(x))for i,x in zip(J,X))
    assert all(len(x)==m and all(type(q)is int for q in x)for x in L)
    assert all(type(q)is int for q in k)and L==[list(row)for row in zip(*L)]
    P={}
    for n in product(range(3),repeat=m):
        P[n]=nb.ceil(quadratic(L,k,n),10**17)
    A=list(zip(*X));B=[[dot(row,x)for row in L]for x in A];v=[dot(k,x)for x in A]
    C={}
    for a,b in product(range(16),repeat=2):
        n=tuple(int(bool(a&i))+int(bool(b&i))for i in J)
        C[a,b]=Q(K*(v[a]+v[b])-dot(A[a],B[b]),K**3)-P[n]
    return C

def row(s,D,rec):
    groups,prices,direct=rec
    assert direct in (0,1) and groups and len({q[0]for q in groups})==len(groups)
    P=defaultdict(dict);R=Counter()
    for one in groups:
        d,J,X,L,k=one
        M=tensor(one)
        for (a,b),v in M.items():
            u,f=D[0,d,a,b]
            R[u]-=H*ETA*f*v
        for i,x in zip(J,X):P[d|i][i]=x
    assert len(P)==len(prices)
    for (t,V),[t0,W] in zip(sorted(P.items()),prices,strict=True):
        assert t0==t and len(W)==16 and all(len(w)==16 and all(type(q)is int and q>=0 for q in w)for w in W)
        for a,b in product(range(16),repeat=2):
            F={i:Q(x[a^i]*x[b^i],K*K)for i,x in V.items() if i&a&b and x[a^i] and x[b^i]}
            if not F:continue
            w=Q(W[a][b],G);assert w>0
            c,f=D[1,t,a,b]
            R[c]+=f*w
            for i,v in F.items():
                c,f=D[0,t^i,a^i,b^i]
                R[c]+=f*H*(v*v/w-2*v)
            for i,j in combinations(F,2):
                y=H*F[i]*F[j]/(18*w)
                if direct:
                    h=i|j
                    for u,v in live.pairs(i,j,1):
                        p=live.canon(1,t^h,i,j,a^h,b^h,u,v)
                        R[s.k['exchange31',p,0]]+=2*y
                        if a!=b:R[s.k['exchange31',p,1]]-=2*y
                else:
                    for l in (i,j):
                        c,f=D[0,t^l,a^l,b^l]
                        R[c]+=f*y
    return nb.norm({i:nb.ceil(v,10**17)for i,v in R.items()if v})

def append(s,records):
    D=patch.positions(s)
    for rec in records:
        R=row(s,D,rec);assert R
        tag='shared' if len(rec[0])==1 else 'exchange' if rec[2] else 'combined'
        s.ge('multipath32.'+tag,R)
    return len(records)

def short():
    L=[[3450000,-2600000],[-2600000,3450000]]
    X=[[K*int(a in (0,j))for a in range(16)]for j in (8,2)]
    q=[5,[2,8],X,L,[540000,540000]]
    T=[]
    for i in (2,8):
        W=[[0]*16 for _ in range(16)]
        W[i][i]=985*G//1000
        W[i][10]=W[10][i]=1192*G//1000
        W[10][10]=994*G//1000
        T.append([i|5,W])
    return [[q],T,0]

def check(s,z):
    from math import isqrt
    D=patch.positions(s)
    def mass(f,d,a,b):
        j,w=D[f,d,a,b]
        return w*z[j]/z[s.one]
    def P(a,b):return mass(0,5,a,b)
    q=short();C=tensor(q[0][0]);R=row(s,D,q)
    deficit=-Q(sum(z[j]*w for j,w in R.items()),max(map(abs,R.values()))*z[s.one])
    assert deficit>0
    M=sum(P(a,b)*C[a,b]for a,b in product(range(16),repeat=2))
    cauchy=upper=single=0
    for i,j in ((2,8),(8,2)):
        W=dict(q[1])[i|5]
        x=(0,j)
        pp=[sum(P(a,b)for a,b in product(range(16),repeat=2)if int(bool(i&a))+int(bool(i&b))==u)for u in range(3)]
        a1=sum(P(a,b)for a in x for b in range(16))
        a2=sum(P(a,b)for a,b in product(x,repeat=2))
        v=[0,Q(264,1000),Q(168,1000)];v[0]=(a1-dot(v,pp))/pp[0]
        assert dot(v,pp)==a1 and dot([y*y for y in v],pp)<=a2
        single+=sum(u*b*b*p for u,(p,b)in enumerate(zip(pp,v)))
        for a,b in product(x,repeat=2):
            U=mass(1,5|i,a|i,b|i)/H;p=P(a,b)
            w=Q(W[a|i][b|i],G)
            upper+=(w*U+p/w)/2-p
            cauchy+=Q(isqrt((p*U*10**40)//1),10**20)-p
    print('Joint four-wing demand',float(ETA*M/2),'M lower',float(M),'normalized violation',float(deficit))
    print('Allowance bracket',float(cauchy),float(upper),'separate upper',float(ETA*single/2))
    assert ETA*single/2<Q(20,100000)<cauchy<=upper<Q(23,100000)<Q(24,100000)<ETA*M/2
    return q

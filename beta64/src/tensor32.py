"""Full 16-mask support certificates. No numerical optimizer in the replay."""
from multipath32 import *
from itertools import combinations_with_replacement
from upper19 import pd
from graph19 import read
import pathrp31 as pr
P=tuple(combinations_with_replacement(range(16),2))
U=tuple(combinations(range(136),2))
SCALE=10**12
FUND=nb.floor(nb.t[0]**4,10**20)
HIGH=nb.floor(min(nb.lam(nb.L[r])[0]**4 for r in (3,5)),10**20)
def arrays(f,d,J,X):
    assert type(f)is type(d)is int and f in (0,1,2) and d in range(16)
    assert len(J)==len(X)>0
    out=[]
    for h,x in zip(J,X):
        assert len(x)==16 and all(type(q)is int for q in x)
        if not f:
            m=h
            assert m in BITS and min(x)>=0
            v=[int(bool(a&m))+int(bool(b&m)) for a,b in P]
        else:
            i,j=h
            assert i in BITS and j in BITS and i!=j
            m=i|j
            v=[int(not(a&i or b&j))+int(not(b&i or a&j)) for a,b in P]
        assert not d&m and all(not x[a]for a in range(16)if a&m)
        out.append((v,[x[a]*x[b]for a,b in P]))
    return out
def demand(f,d,J,X,code):
    B=arrays(f,d,J,X)
    assert len(code)==136+len(U) and all(type(q)is int for q in code)
    Y=code[:136];sk=[[0]*136 for t in P]
    for (l,k),q in zip(U,code[136:]):sk[l][k]=q;sk[k][l]=-q
    m=max(abs(q)for x in X for q in x)**2
    assert m>0
    for l in range(136):
        M=[[0]*16 for t in range(16)]
        for k,(a,b)in enumerate(P):
            M[a][b]=M[b][a]=m*(sk[l][k]-Y[k])+SCALE*sum(v[l]*u[k]for v,u in B)
        assert pd(M)
    den=SCALE*K*K*(2 if f else 1)
    return {(a,b):Q(m*Y[k],den)*(1+(a!=b))for k,(a,b)in enumerate(P)}
def zrow(s,d,f,J,X):
    A=Counter()
    for (i,j),x in zip(J,X):
        for a,b in product(range(16),repeat=2):
            if x[a]*x[b]==0:continue
            c=Q(x[a]*x[b],K*K)
            for r in ((1,)if f==1 else (3,5)):
                for u,v in live.pairs(i,j,r):
                    name=live.canon(r,d,i,j,a,b,u,v)
                    A[s.k['exchange31',name,0]]+=c
                    if a!=b:A[s.k['exchange31',name,1]]-=c
        if f==2:
            A[s.sq(6,0,0,0,3-d.bit_count())]+=HIGH*Q(max(abs(y)for y in x)**2,K*K)
    return A
def price_row(s,D,rec):
    f,d,J,X,code=rec
    assert f in (1,2)
    M=demand(f,d,J,X,code)
    R=zrow(s,d,f,J,X)
    h=FUND if f==1 else HIGH
    for (a,b),v in M.items():
        u,r=D[f,d,a,b];R[u]-=h*v*r
    return nb.norm({i:nb.ceil(v,10**18)for i,v in R.items()if v})


def output(s,D,rec):
    groups,prices,direct=rec
    assert direct in (0,1) and groups and len({q[0]for q in groups})==len(groups)
    P=defaultdict(dict);R=Counter()
    for one in groups:
        d,J,X,code=one
        M=demand(0,d,J,X,code)
        for (a,b),v in M.items():
            u,f=D[0,d,a,b]
            R[u]-=H*ETA*f*v
        assert len(set(J))==len(J)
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
        if len(rec)==5:
            R=price_row(s,D,rec);tag='fund' if rec[0]==1 else 'high'
        else:
            R=output(s,D,rec);tag='gram'if rec[2]else 'cap'
        assert R
        s.ge('tensor32.'+tag,R)

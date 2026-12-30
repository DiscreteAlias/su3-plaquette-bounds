"""Directed, simultaneous feasibility test for the complex vertex projection."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product, combinations_with_replacement
from math import isqrt
from pathlib import Path
import sys
import numpy as np

if not __debug__:
    raise SystemExit('Enable assertions.')
if __name__=='__main__':
    sys.path.insert(0,str(Path(__file__).resolve().parent))

import boundary35
import coef19
import proved
import hull38
import two37

K = 10**40
D = 10**37
J = (0,3,4,5,7,9,11)
BAR = (0,1,2,3,4,9,10,11,12,5,6,7,8)
AX, BX = np.triu_indices(7)
SAME = (AX<5)==(BX<5)
POLYS = np.array(list(product(range(7),repeat=4)))
ODD = (POLYS>=5).sum(axis=1)


def center(a,b):
    v=round((a+b)*K/2)
    assert v-1<=a*K<=b*K<=v+1
    return int(v)


def root(a):
    h=isqrt(a*10**100//1)
    return Q(h,10**50),Q(h+1,10**50)


def point(i):
    s = Q((-100,-20,82,195,300,-150,-94,-13,130,-150,-94,-13,130)[i],100)
    z=(4*s-3)/9
    if i<5:
        lo=hi=Q(0)
    else:
        ll,hh=root(2*s+3)
        lo=root((3-hh)**3*(1+ll)/4)[0]
        hi=root((3-ll)**3*(1+hh)/4)[1]
    x=coef19.B*s/3
    term=value=Q(1)
    for j in range(1,91):
        term*=x/j
        value+=term
    tail=abs(term*x/91)/(1-abs(x)/92)
    c,d=two37.exact_c()
    sign=1 if i<9 else -1
    return [K,center(z,z),center(z*z,z*z),center((value-tail)/d,(value+tail)/c),
            center(lo*lo,hi*hi),sign*center(lo,hi),sign*center(*sorted((z*lo,z*hi)))]


def characters():
    T,e,_=coef19.sums(n=88)
    v=[T[j] for j in ((0,0),(1,0),(0,1),(2,0),(0,2),(1,1))]
    rec=[(Q(T[0,0])/(c+e),(T[0,0]+e)/c) for c in v]
    rec[0]=(Q(1),Q(1))
    X=np.array([0,1,1,0,0,0])
    Y=np.array([0,1,-1,0,0,0])
    XY=np.array([0,-1,1,1,-1,0])
    XX=np.array([2,1,1,1,1,2])
    YYbar=np.array([2,-1,-1,-1,-1,2])
    X,Y,XY,XX,YYbar=[u.astype(object) for u in (X,Y,XY,XX,YYbar)]
    one=np.array([1,0,0,0,0,0],dtype=object)
    polys=[one,Q(2,9)*X-Q(1,3)*one,Q(4,81)*XX-Q(4,27)*X+Q(1,9)*one,
           Q(1,4)*YYbar,Q(1,2)*Y,Q(1,9)*XY-Q(1,6)*Y]
    def coeff(row):
        return [center(*sorted((Q(x)*a,Q(x)*b))) for x,(a,b) in zip(row,rec,strict=True)]+[0]
    R=[coeff(row) for row in polys]
    R.insert(3,[K]*7)
    return np.array(R,dtype=object)


def invertible(A):
    # Prove a uniform row sum bound for the true inverse via a rational approximate inverse.
    T=np.array(A[:,J],float)/K
    B=np.array([[round(float(x)*K) for x in row]for row in np.linalg.inv(T)],dtype=object)
    N=max(abs(B).sum(axis=1))
    E=max(abs(B@A[:,J]-np.eye(7,dtype=object)*K**2).sum(axis=1))+7*N
    assert 0<=E<K*K and N*K < 4*(K*K-E)


@lru_cache(None)
def orbit_data():
    pairs=list(combinations_with_replacement(range(13),2))
    def canonical(r):
        p,q=sorted((tuple(sorted(r[:2])),tuple(sorted(r[2:]))))
        return p+q
    def flip(r):return canonical(tuple(BAR[i] for i in r))
    sites=[p+q for p,q in combinations_with_replacement(pairs,2) if p+q<=flip(p+q)]
    inv={s:i for i,s in enumerate(sites)}
    jj=[];ss=[]
    for r in product(range(13),repeat=4):
        a=canonical(r)
        b=flip(a)
        jj.append(inv[min(a,b)])
        ss.append((a<b)-(b<a))
    jj=np.array(jj)
    counts=np.bincount(jj)
    assert len(sites)==2206 and all(16%int(x)==0 for x in counts)
    return sites,jj,np.array(ss),16//counts[jj]


def contract(M,V):
    n=M.shape[1]
    assert V.shape==(28,n**4)
    V=V.reshape(28,n,n,n,n)
    for j in range(4):
        V=np.tensordot(V,M,axes=([1],[1]))
    return V.reshape(28,-1)


def target(keys,p):
    assert len(p)==1523 and all(type(x) is int and x>=0 for x in p)
    proved.setkeys(keys)
    ix,n=proved.baseidx()
    ww=[a*(96//int(t)) for a,t in zip(p,n[:-1],strict=True)]+[0]
    C=np.array(ww,dtype=object)[ix].reshape(7,7,2401).transpose(2,0,1)
    U=np.column_stack(boundary35.blocks()).astype(object)
    Y=(U.T@C@U)[:,AX,BX].T
    R=characters()
    assert abs(R).max()<256*K
    A=contract(R,Y)
    A*=np.array([1 if j%4<2 else -1 for j in ODD],dtype=object)
    assert not np.any(A[SAME][:,ODD%2==1]) and not np.any(A[~SAME][:,ODD%2==0])
    return A,4*(256*K)**3*abs(Y).sum(axis=1).max()


def achieved(V):
    sites,jj,sign,sw=orbit_data()
    W=(V[jj].T*sw.astype(object)[None,:])
    W[~SAME]*=sign.astype(object)[None,:]
    F=np.array([point(i) for i in range(13)],dtype=object).T
    assert abs(F).max()<256*K
    invertible(F)
    A=contract(F,W)
    return A,4*(256*K)**3*abs(W).sum(axis=1).max()


def verify(keys,p,matrices):
    assert len(matrices)==2206 and all(len(r)==28 and all(type(y)is int for y in r)for r in matrices)
    V=np.array(matrices,dtype=object)
    A,ea=target(keys,p)
    T,et=achieved(V)
    a=96*sum(p)
    b=16*D
    assert a>0
    num=abs(A*b-T*a).max()+ea*b+et*a
    assert type(num)is int
    # Every ordered mass is at least 1/16 times its guarded orbit mass.
    guard=-(-(16*D*7*4**4*num)//(a*b*K**4))
    print('residual',float(Q(num,a*b*K**4)), 'guard',guard/D,flush=True)
    W=np.empty((len(V),7,7),dtype=object)
    W[:,AX,BX]=W[:,BX,AX]=V
    W[:,np.arange(7),np.arange(7)]-=guard
    for M in W:hull38.positive(M)
    return guard

def projected_rows(s,p):
    """Keep each inequality intrinsic to the vertex coordinates and audit its slack."""
    assert len(p)==1523 and min(p)>0
    pure=0
    terms=[]
    coords=(s.y,s.one)
    for i,row in enumerate(s.eq+[s.onevec]+s.rows[:171154]):
        if all(4735<=j<6258 for j in row):
            assert i>len(s.eq) and sum(p[j-4735]*v for j,v in row.items())>0
            pure+=1
            continue
        # Only the vertex block, charge, and constant enter a projected price.
        local=[(j-4735,v) for j,v in row.items() if 4735<=j<6258]
        if local or any(k in row for k in coords):
            terms.append((i, max(map(abs,row.values())), row.get(s.y,0), row.get(s.one,0), local))
    print('Strict pure vertex comparisons',pure,'projected terms',len(terms),flush=True)
    assert pure==4213 and len(terms)==10010
    return terms


def budget(s,terms,p,weights):
    """Upper bound on one projected charge requirement using downward rounding."""
    b=weights[len(s.eq)]
    g=h=0
    unit=sum(p)
    for i,m,y,k,local in terms:
        if i>=len(weights):
            break
        w=weights[i]
        if w:
            g+=w*y//m
            b-=w*k//m
            h+=sum((w*v//m)*p[j] for j,v in local)
    assert g>0 and b*unit>h
    return Q(b*unit-h,g*unit)


def witness(keys):
    from graph19 import read
    p,V = read('projection39')
    guard = verify(keys,p,V)
    assert guard==4621215207154
    print('All complex products matched with 2206 orbit masses PASS', flush=True)
    return p


def projected(s,checkpoints):
    from graph19 import read
    from newbase import t,delta
    p=witness(s.k)
    terms=projected_rows(s,p)
    # Compare exactly the 23 price combinations through edge39.
    vals=[]
    for tag,end,_ in checkpoints:
        if end>171154:
            break
        g=budget(s,terms,p,read('dual'+tag))
        vals.append(t[0]+delta[0]*g)
    assert len(vals)==23 and max(vals)<Q('0.50251161630032')
    print('Projected ceiling for 23 earlier budgets below 0.50251161630032 PASS',flush=True)


if __name__=='__main__':
    from check_path31 import Quick
    witness(Quick().k)

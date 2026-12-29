"""Axial Gram tests with measured path exchange. Floats choose prices only."""
from fractions import Fraction as Q
from collections import Counter
from itertools import product, combinations
import adjacent30 as ad
import patch28 as patch
import newbase as nb
if not __debug__:raise SystemExit('assertions required')
BITS=(1,2,4,8)
N={1:18,3:72,5:64}
MODES={1:[1],2:[3,5]}
SCALE=10**9

def caps(s,d,r):
    k=5-d.bit_count()
    assert 1<=k<=3
    return [s.sq(0,l,l,l,k) for l in ad.high.SIG[r]]

def row(s,D,rec,relax=False):
    mode,d,coeff,pays,rho=rec
    assert type(mode)is int and mode in MODES and type(d)is int and 1<=d<16
    assert len(coeff)==4 and type(rho)is int and 0<=rho<=SCALE
    assert len(pays)==16 and all(len(l)==16 and all(type(z)is int and z>=0 for z in l)for l in pays)
    M={}
    for i,c in zip(BITS,coeff):
        assert len(c)==16 and all(type(z)is int and z>=0 and (z==0 or i&d&a) for a,z in enumerate(c))
        if any(c):M[i]=c
    assert M
    R=Counter()
    def add(f,a,b,t,m=0):
        j,z=D[f,d^m,a^m,b^m]
        R[j]+=z*t
    H=sum(ad.COST[r]for r in MODES[mode])
    U=Counter()
    for a,b in product(range(16),repeat=2):
        F={i:Q(c[a]*c[b],SCALE*SCALE) for i,c in M.items() if c[a]*c[b]}
        w=Q(pays[a][b],SCALE)
        if not F:continue
        assert w>0
        add(mode,a,b,w)
        for i,u in F.items():
            add(0,a,b,H*(u*u/w-2*u),i)
        for i,j in combinations(F,2):
            g=F[i]*F[j]/w
            U[i,j]=max(U[i,j],g)
    for i,j in U:
        B=0 if relax else U[i,j]*rho/SCALE
        for r in MODES[mode]:
            v=ad.COST[r]/N[r]
            for k in caps(s,d,r):
                R[k]+=2*B*v
            for a,b in product(range(16),repeat=2):
                e=M[i][a]*M[i][b]*M[j][a]*M[j][b]
                if not e:continue
                t=Q(e,SCALE**3*pays[a][b])
                if t>B:
                    add(0,a,b,(t-B)*v,i)
                    add(0,a,b,(t-B)*v,j)
    return nb.norm({j:nb.ceil(v,10**16)for j,v in R.items()if v})

def append(s,plan):
    D=patch.positions(s)
    for rec in plan:
        R=row(s,D,rec);assert R
        s.ge('path31.'+str(rec[0])+('.shared'if rec[-1]else'.norm'),R)
    return len(plan)

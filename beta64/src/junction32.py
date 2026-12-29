"""Two incident arms conditioned on their single common translated corner."""
from outer32 import *
from fractions import Fraction as Q
K=10**7
def tables(s,D,f,d,h):
    i=bits[h];j=bits[(h+1)%4]
    L=[[Counter()for _ in range(5)]for g in range(2)]
    for side,bit in enumerate((i,j)):
        J=sets(s,f,d,bit)
        for (t,u),B in J.items():
            g=u[2*side]
            if not side:L[g][0].update(B)
            if t&1:L[g][1+side].update(B)
            if t==3:L[g][3+side].update(B)
    T=Counter()
    for a,b in product(range(16),repeat=2):
        if a&i and b&j:
            k,v=D[f,d,a,b];T[k]+=v
    return T,L
def row(T,L,code):
    sign,prices=code
    assert sign in (-1,1)and len(prices)==2
    R=Counter({k:2*sign*q for k,q in T.items()})
    for J,(a,b)in zip(L,prices):
        assert type(a)is type(b)is int and a>0
        h=Q(a,K);m=Q(b,K)
        for H,w in zip(J,(m*m/h,-2*m,-2*sign*m/h,h,1/h)):
            for k,v in H.items():R[k]+=v*w
    return nb.norm(R)
def append(s,records):
    D=p.patch.positions(s)
    for f,d,h,code in records:
        assert f in range(3)and d in DSET and h in range(4)
        R=row(*tables(s,D,f,d,h),code);assert R
        s.ge('junction32.'+str(f),R)

"""Dual prices for a centered exchange across two reflected paths."""
from crossgeo31 import *
FAC=10**6;PR=FAC**2
def psd(a,b,c,x,y,z):
    return min(a,b,c,a*b-x*x,a*c-y*y,b*c-z*z,a*b*c+2*x*y*z-a*z*z-b*y*y-c*x*x)>=0
def form(data,rec):
    mode,i,j,d,grams,prices=rec
    assert all(type(b)is int for b in (mode,i,j,d))
    assert mode in COST and i in BITS and j in BITS and i!=j and 0<=d<=15 and not d&(i|j)
    S=[k for k in range(16)if not k&(i|j)]
    assert len(grams)==3 and all(len(v)==4 and all(len(g)==4 and all(type(x)is int for x in g)for g in v)for v in grams)
    assert len(prices)==10
    R=Counter()
    for (a,b),p in zip(combinations_with_replacement(range(4),2),prices):
        assert len(p)==3 and all(type(y)is int for y in p)
        A,B,C=(sum(u*v for u,v in zip(g[a],g[b]))for g in grams)
        assert psd(*p,C-A,C-B,-C)
        L=Q(1+(a!=b),2*PR)
        for k,z in zip((i,j),p[1:]):
            h,w=data[mode,d|k,S[a]|k,S[b]|k];R[h]+=L*z*w
        for f,t in enumerate(COST[mode]):
            if t:
                h,w=data[f,d,S[a],S[b]];R[h]+=L*t*w*(p[0]-2*A-2*B+2*C)
    return nb.norm({k:nb.ceil(v,GRID)for k,v in R.items()if v})
def append(s,plan):
    data=wing.positions(s)
    for rec in plan:
        R=form(data,rec)
        assert R
        s.ge('centergeo31.'+str(rec[0]),R)
    return len(plan)

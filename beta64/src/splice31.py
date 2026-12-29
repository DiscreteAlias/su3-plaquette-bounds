"""Real two-end products shared across all parallel exterior resolutions."""
import leap30 as lp, rotate29 as rot, rows26 as rr, newbase as nb
from collections import Counter
from functools import lru_cache
from fractions import Fraction as Q
from itertools import product
from math import sqrt
if not __debug__:raise SystemExit('assertions required')
@lru_cache(None)
def sites(k,l,r):
 assert type(k)is type(l)is type(r)is int and k in range(4) and l in range(4) and r in range(3)
 def num(g):return g if r==0 else 3-sum(g) if r==1 else g[0]
 return tuple(a for a,(name,g,h,n) in enumerate(rot.SITES[:-4]) if name==('seven','R','J')[r] and (num(g),num(h))==(k,l))
@lru_cache(None)
def parameters(m):
 if m!=4:return lp.parameters(m)
 g=rot.G2
 v=(Q(0),Q(1),Q(1),Q(19,10))
 p=rr.gaps[:4];q=[p[i]for i in lp.BAR]
 return g,tuple(int(lp.GRID*((v[i]+v[j])/2+(p[i]*q[j]+p[j]*q[i])/(4*lp.TH*g)))for i,j in lp.PAIR)
def support(mode,code):
    """Check the ten 4 by 4 matrix supports with strictly positive pivots."""
    g,f=parameters(mode)
    assert len(code)==55 and all(type(a)is int for a in code)
    Z=code[:10]
    K=[[0]*10 for _ in PAIR]
    for (i,j),a in zip(SKEW,code[10:],strict=True):
        K[i][j]=a;K[j][i]=-a
    for i,t in enumerate(f):
        H=[[0]*4 for _ in range(4)]
        for k,(a,b) in enumerate(PAIR):
            H[a][b]=H[b][a]=K[i][k]-Z[k]+(t if k==0 else 0)
        assert rr.pd(H)
    P=[[Q()]*4 for _ in range(4)]
    for z,(a,b) in zip(Z,PAIR):
        P[a][b]=P[b][a]=2*TH*g*Q(z,GRID)
    P[0][0]+=TH**2
    return P
def row(s,rec):
 k,l,i,j,m,r,t,lo,hi=rec
 assert type(m)is type(i)is type(j)is int and m in (1,2,3,4) and 0<=i<=2 and 0<=j<=2 and r!=t
 R=Counter()
 for a,code in zip(sites(k,l,r),lo,strict=True):
    n,col,*_=rot.indices(s,a,i,j)
    if code:
        P=support(m,code)
        for b,c in product(range(n+1),repeat=2):R[col(i,j,b,c)]-=P[min(3,b)][min(3,c)]
    else:R[col(i,j,0,0)]-=lp.TH**2
 for a,(rate,codes) in zip(sites(k,l,t),hi,strict=True):
    n,col,*_=rot.indices(s,a,i,j)
    assert type(rate)is int and rate>0
    u=Q(rate,10**10)
    sig=[(1,u/2),(2,1/(2*u))]if m==4 else [(m,Q(1))]
    for (h,c),prices in zip(sig,codes,strict=True):
        assert all(type(v)is int and v>0 for v in prices)
        z=lp.outputs(n,i,j,h)
        Z=sum(w/v for (key,w),v in zip(z,prices,strict=True))
        for ((b,d,g),w),v in zip(z,prices):R[col(b,d,g,g)]+=v*Z*c
 return nb.norm({k:nb.ceil(a,10**16)for k,a in R.items()})
def append(s,plan):
 for rec in plan:
    R=row(s,rec);assert R
    s.ge('splice31.'+str(rec[4])+'.'+str(rec[5])+str(rec[6]),R)
PAIR,SKEW,TH,GRID=lp.PAIR,lp.SKEW,lp.TH,lp.GRID

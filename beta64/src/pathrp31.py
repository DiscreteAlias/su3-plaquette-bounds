"""Actual exchanged paths priced by both translated exterior marginals and axial reflection."""
import path31 as p
from path31 import Q,ad,N,MODES,BITS,SCALE,patch,Counter,product,combinations,nb
import rows26 as rr
import math
if not __debug__:raise SystemExit("assertions required")
GRID=10**10
def near(i,d):
    a=BITS.index(i)
    return tuple(int(bool(d&BITS[(a+j+1)%4])) for j in range(3))
def outside(s,d,i,j,r):
    assert i!=j and i&d and j&d
    def outer(u,v):
        if r==1:
            g=near(u,d^u^v);z=near(u,d^u)
            return [([s.k[rr.key('R',0,w,w,w,g,h)] for w in ad.high.SIG[r]],
                     [s.k[rr.key('R',0,0,0,0,z,h)]])for h in rr.P]
        k=5-d.bit_count()
        return [([s.k[rr.key('seven',0,w,w,w,k,h)] for w in ad.high.SIG[r]],
                 [s.k[rr.key('seven',0,0,0,0,k-1,h)]])for h in range(4)]
    A=outer(i,j);B=outer(j,i)
    # Every pair of exterior masks is allowed, including redundant combinations.
    return A,B
def farrow(s,d,i,j,r,code):
    A,B=outside(s,d,i,j,r)
    assert len(code)==len(A)+len(B)
    assert all(len(t)==2 and all(type(q)is int and q>=0 for q in t)for t in code)
    for a,b in code[:len(A)]:
        for c,e in code[len(A):]:
            assert (a+e)*(b+c)>=GRID*GRID
    R=Counter()
    for (a,b),(u,v)in zip(code,A+B):
        for h in u:R[h]+=Q(a,GRID)
        for h in v:R[h]+=Q(b,GRID)
    return R

def primary(s,D,old):
    mode,d,c,pays,_=old
    assert type(mode)is int and mode in MODES and type(d)is int and 1<=d<16
    assert len(c)==4 and len(pays)==16 and all(len(l)==16 and all(type(z)is int and z>=0 for z in l)for l in pays)
    assert all(len(w)==16 and all(type(z)is int and z>=0 and (z==0 or i&d&a) for a,z in enumerate(w))for i,w in zip(BITS,c))
    R=Counter();theta={}
    H=sum(ad.COST[r]for r in MODES[mode])
    for a,b in product(range(16),repeat=2):
        F={i:Q(t[a]*t[b],SCALE*SCALE)for i,t in zip(BITS,c)if t[a]*t[b]}
        if not F:continue
        w=Q(pays[a][b],SCALE);assert w>0 and pays[a][b]==pays[b][a]
        j,z=D[mode,d,a,b];R[j]+=w*z
        for i,u in F.items():
            j,z=D[0,d^i,a^i,b^i];R[j]+=H*(u*u/w-2*u)*z
        for i,j in combinations(F,2):
            theta.setdefault((i,j),{})[a,b]=F[i]*F[j]/w
    return R,theta

def row(s,D,rec,drop_rp=False):
    old,code=rec
    R,T=primary(s,D,old)
    mode,d=old[:2]
    assert len(code)==len(T)*len(MODES[mode])
    index=0
    for (i,j),theta in T.items():
        selected=sorted(a for a,b in theta if a==b)
        for r in MODES[mode]:
            far,tau,lap,ratio=code[index];index+=1
            A=farrow(s,d,i,j,r,far)
            assert type(tau)is int and tau>=0
            assert len(lap)==len(selected)*(len(selected)-1)//2 and all(type(t)is int and t>=0 for t in lap)
            assert len(ratio)==len(theta) and all(type(t)is int and t>0 for t in ratio)
            v=ad.COST[r]/N[r]
            z=Q(tau,GRID)
            for k,w in A.items():R[k]+=v*w*z
            C=Counter(theta)
            if not drop_rp:
                for t,(a,b)in zip(lap,combinations(selected,2)):
                    w=Q(t,GRID)
                    C[a,a]+=w;C[b,b]+=w;C[a,b]-=w;C[b,a]-=w
            for (a,b),t in zip(sorted(theta),ratio):
                q=abs(C[a,b])-z
                if q<=0:continue
                # Path i is occupied on the d-j side, j on the d-i side.
                for m,h in ((j,Q(t,GRID)),(i,Q(GRID,t))):
                    k,w=D[0,d^m,a^m,b^m];R[k]+=v*q*w*h
    return nb.norm({j:nb.ceil(v,10**17)for j,v in R.items()if v})

def append(s,plan):
    D=patch.positions(s)
    for rec in plan:
        R=row(s,D,rec);assert R
        s.ge('pathrp31.'+str(rec[0][0]),R)
    return len(plan)

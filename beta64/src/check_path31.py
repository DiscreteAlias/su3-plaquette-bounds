"""An exact bent-pair diagnostic using both translated masks."""
from fractions import Fraction as Q
from itertools import product, combinations
from math import isqrt
import path31 as p
import pathrp31 as q
from graph19 import read,tu
from newbase import State

if not __debug__:raise SystemExit('assertions required')
class Quick(State):
    def __init__(self):
        self.k={tu(w):i for i,w in enumerate(read('keys30'))}
        self.one=self.k['old','one']
        self.tags=[];self.rows=[]

def rootlo(x):
    return Q(isqrt((x*10**40)//1),10**20)

def check(s,z):
    T=z[s.one]
    D=p.patch.positions(s)
    H=p.ad.COST[1]
    def W(f,d,a,b):
        j,w=D[f,d,a,b]
        return w*z[j]/T
    def R(i,h,r):
        g=q.near(i,0 if r else 3^i)
        return sum(Q(z[s.k[q.rr.key('R',0,t,t,t,g,h)]],T)for t in ([1,2]if r else [0]))
    labels=[1,2,7,11]
    x=[[13,0,9,9],[0,13,9,9]]
    w=[[169,0,124,126],[0,169,126,124],[124,126,63,34],[126,124,34,63]]
    tau=Q(9**4,63)
    def cost(h):
        n=sum(h)
        if n<2:return Q(1),Q(0)
        if n==2:return Q(2,3),Q(1,2)
        return Q(1,4),Q(3)
    prices=[cost(h)for h in q.rr.P]
    assert min((a+e)*(b+c)for (a,b),(c,e)in product(prices,repeat=2))>=1
    V=sum(R(i,h,1)*cost(h)[0]+R(i,h,0)*cost(h)[1] for i in (1,2)for h in q.rr.P)
    base=shared=norm=optimum=0
    single=[0,0]
    for a,b in product(range(4),repeat=2):
        if not w[a][b]:continue
        u,t=labels[a],labels[b]
        C=W(1,3,u,t)
        F=[c[a]*c[b]for c in x]
        A=[W(0,3^i,u^i,t^i)if i&u&t else 0 for i in (1,2)]
        base+=w[a][b]*C
        for l in range(2):
            base+=H*A[l]*(Q(F[l]**2,w[a][b])-2*F[l])
            single[l]+=F[l]*(rootlo(C*H*A[l])-H*A[l])
        theta=Q(F[0]*F[1],w[a][b])
        norm+=2*theta*rootlo(A[0]*A[1])
        K=sum(f*f*e for f,e in zip(F,A))+Q(F[0]*F[1],9)*rootlo(A[0]*A[1])
        optimum+=2*rootlo(C*H*K)-2*H*sum(f*e for f,e in zip(F,A))
        shared+=max(0,theta-tau)*sum(A)
    shared+=tau*V
    required=-base*18/H
    print('2 sum theta D C bound',float(shared),'required',float(required),'norm',float(norm))
    print('row deficit',float((required-shared)*H/18),'single slack',list(map(float,single)))
    print('optimized norm-only slack',float(optimum))
    assert optimum>0 and min(single)>0 and shared<required<norm
    # Same row using rounded integer parameters in the main replay.
    coeff=[[0]*16 for _ in p.BITS];pays=[[0]*16 for _ in range(16)]
    for a,u in enumerate(labels):
        for k in range(2):coeff[k][u]=p.SCALE*x[k][a]
        for b,v in enumerate(labels):pays[u][v]=p.SCALE*w[a][b]
    far=[[-((-v*q.GRID)//1)for v in t]for t in prices]*2
    old=[1,3,coeff,pays,0]
    code=[[far,(tau*q.GRID)//1,[0],[q.GRID]*4]]
    row=q.row(s,D,[old,code])
    val=Q(sum(z[k]*v for k,v in row.items()),T*max(map(abs,row.values())))
    assert val<0
    print('rounded normalized deficit',float(-val))
    return [old,code]

def geometry():
    bits=(1,2,4,8)
    for L in (4,6,8,10000):
        def add(x,y):return tuple((a+b)%L for a,b in zip(x,y))
        origin=(0,0)
        shifts={i:add(origin,u)for i,u in zip(bits,[(1,0),(0,1),(-1,0),(0,-1)])}
        def far(i):
            return {add(shifts[i],u)for u in shifts.values()}-{origin}
        for i,j in combinations(bits,2):
            assert len(far(i))==len(far(j))==3
            assert not ((far(i)|far(j))&({origin}|set(shifts.values())))
            straight=add(shifts[i],shifts[j])==origin
            assert len(far(i)&far(j))==(1 if L==4 and straight else 0 if straight else 1)
        for i in bits:
            for d in range(16):
                assert sum(q.near(i,d))==d.bit_count()-int(bool(i&d))
    print('two-view geometry checked')

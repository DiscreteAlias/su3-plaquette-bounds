"""Dual of simultaneous conditional real-trace matrices on four wings."""
from lift30 import Model,Block,T,ib,simple,unit,ix,accepted,Q,K,H,add
from itertools import product
from collections import Counter,defaultdict
from functools import lru_cache
from rotate29 import ETA,BASE,dual
from newbase import norm
from graph19 import read
if not __debug__:raise SystemExit('Enable assertions')
def bits(a,i):return tuple(a>>((i+j)%4)&1 for j in (1,2,3))
def side(a,i):return sum(x<<j for j,x in enumerate(bits(a,i)))
def mask(v,i):return v>>i&1
def tri(x,y):return min(x,y),max(x,y)
class Common(Model):
 def __init__(self,d,a):
    assert 0<d<255 and 0<a<255
    self.var={};self.labels=[];self.nonneg=set();self.lin=[];self.blocks=[]
    self.d,self.a=d,a
    self.kind=d*256+a
    self.prims=[]
    self.targets={}
    for D,A,B in product(range(1,16),repeat=3):
        I=D&A&B
        if I:
            vals=tuple(sorted(ix(self.bin(D,A,B,i)) for i in range(4) if I>>i&1))
            self.targets[D,A,B]=vals
    self.build()
 def bin(self,d,a,b,i):
    return mask(self.d,side(d,i)),mask(self.a,side(a,i)),mask(self.a,side(b,i))
 def gram(self,n,*tag):
    z=simple(n);self.blocks.append((tag,0,z))
    def idx(i,j):return self.id(*tag,*tri(i,j))
    for i in range(n):
        z.diag[i][idx(i,i)]=1
        for j in range(i):unit(z,i,j,idx(i,j),1)
    return idx
 def pos(self,*args):
    j=self.id(*args);self.nonneg.add(j);return j
 def build(self):
    Y=[self.gram(8,'transverse',i)for i in range(3)]
    X={(i,d,k):self.gram(4,'axial',i,d,k)for i,d,k in product(range(3),range(2),range(2))}
    self.first=len(self.blocks)
    for u in sorted(set(self.targets.values())):
        n=len(u);z=simple(n);g=self.pos('wing',u)
        for i,v in enumerate(u):
            for j in range(i):unit(z,i,j,g,-18)
            z.diag[i][g]=18*(16+n)
            z.diag[i][self.pos('h',v)]=-17*(17+n)
        self.blocks.append((u,1,z))
    self.mid=len(self.blocks)
    for i,u in enumerate(ib):
        d,a,b=u
        for j,v in enumerate(ib):
            e,h,l=v;dk=tri(d,e)
            z=simple(2)
            z.diag[0][self.id('cell',dk)]=1
            z.diag[1][self.pos('word',dk)]=1
            for w in (u,v):
                add(z.diag[0],self.id('cost',ix(w)),Q(1,2))
                add(z.diag[1],self.pos('h',ix(w)),Q(1,2))
            for k in range(3):
                for r in [Y[k](i,j),X[k,d,e](2*a+h,2*b+l)]:
                    if k==0:add(z.diag[0],r,-1)
                    if k==1:
                        add(z.diag[0],r,1);unit(z,1,0,r,Q(-1,2))
                    if k==2:
                        add(z.diag[0],r,-1);add(z.diag[1],r,-1);unit(z,1,0,r,1)
            self.blocks.append(((u,v),2,z))
 def budget(self,s,k=0):
    V=defaultdict(Counter)
    for (f,d,a,b),(j,h) in H.positions(s).items():
        if f==1 and (d&a&b):
            V[self.id('wing',self.targets[d,a,b])][j]+=h/BASE
        if f==0:
            for i in range(4):
                if (d|a|b)>>i&1==0:V[self.id('cost',ix(self.bin(d,a,b,i)))][j]+=h
    def g(u):
        v=sum(k<<i for i,k in enumerate(u));n=mask(self.d,v)
        assert n==mask(self.d,sum(k<<(2-i) for i,k in enumerate(u)))
        return n
    for p,q in product(ib,repeat=2):
        dk=tri(g(p),g(q))
        for a in range(3):
            i=s.k[H.key('R',a,a,a,a,p,q)]
            if a:V[self.id('word',dk)][i]+=4/BASE
            else:V[self.id('cell',dk)][i]+=4
    return V
def price(s,m,x):
    occ=accepted(m,x)
    R=Counter()
    for i,r in m.budget(s).items():
        for j,h in r.items():R[j]+=h*x[i]
    assert len(m.labels)==len(x)
    return norm(R),occ
def append(s,plan):
    for d,a,x in plan:
        m=Common(d,a);r,occ=price(s,m,x)
        s.ge('condition30',r)

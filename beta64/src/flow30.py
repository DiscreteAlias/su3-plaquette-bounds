"""Arbitrary conditioning functions on complete near and reflected wings."""
from common30 import *
from conditional30 import rotated
class Flow(Common):
 def __init__(self,group,codes):
    assert len(group)==512 and all(type(t)is int for t in group)
    n=max(group)+1
    assert 1<=n<=32 and set(group)==set(range(n)) and len(codes)==4
    self.group=group;self.codes=codes;self.kind='flow';self.n=n
    self.var={};self.labels=[];self.nonneg=set();self.lin=[];self.blocks=[]
    self.targets={}
    for d,a,b in product(range(1,16),repeat=3):
        if d&a&b:self.targets[d,a,b]=tuple(sorted(self.index(d,a,b,i)for i in range(4) if d&a&b&(1<<i)))
    self.build()
 def index(self,d,a,b,i):return self.group[64*side(d,i)+8*side(a,i)+side(b,i)]
 def build(self):
    n=self.n
    E=self.gram(n,'response');D=self.gram(n,'double')
    self.first=len(self.blocks)
    for u in sorted(set(self.targets.values())):
        k=len(u);z=simple(k);g=self.pos('wing',u)
        for i,v in enumerate(u):
            for j in range(i):unit(z,i,j,g,-18)
            z.diag[i][g]=18*(16+k)
            z.diag[i][self.pos('h',v)]=-17*(17+k)
        self.blocks.append((u,1,z))
    self.mid=len(self.blocks)
    for i in range(n):
        for j in range(i+1):
            z=simple(2)
            for w in (i,j):
                add(z.diag[0],self.id('cost',w),Q(1,2))
                add(z.diag[1],self.pos('h',w),Q(1,2))
            z.diag[1][self.pos('word')]=1
            for r in (E(i,j),self.pos('exchange')):
                add(z.diag[0],r,1);unit(z,1,0,r,Q(-1,2))
            r=D(i,j);add(z.diag[0],r,-1);add(z.diag[1],r,-1);unit(z,1,0,r,1)
            self.blocks.append(((i,j),2,z))
 def budget(self,s,k=0):
    V=defaultdict(Counter)
    for (f,d,a,b),(j,h) in H.positions(s).items():
        if f==1 and d&a&b:V[self.id('wing',self.targets[d,a,b])][j]+=h/BASE
        if f==0:
            for i in range(4):
                if (d|a|b)>>i&1==0:V[self.id('cost',self.index(d,a,b,i))][j]+=h
    R=V[self.pos('exchange')]
    for k,code in enumerate(self.codes):
        V[self.pos('word')][s.sq(1,1,1,1,k)]+=8/BASE
        if code:
            q,u,v=rotated(s,k);A,L,B=dual(code,Q(0))
            R[q]+=4*ETA*A
            for j in u:R[j]-=4*ETA*L
            for j in v:R[j]+=4*ETA*B
    return V
def append(s,plan):
    for g,c,x in plan:
        m=Flow(g,c);r,occ=price(s,m,x)
        assert r and occ['response']
        s.ge('flow30',r)

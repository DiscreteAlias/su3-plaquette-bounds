"""Conditional off-diagonal prices on two faces and their reflected wings."""
from signed29 import *
import verifyprice29 as cert
from graph19 import read
ib=tuple(product((0,1),repeat=3))
T=floor(6*t[0]**3,10**14)
def ix(q):return (q[0],*sorted(q[1:]))
def qtype(a,B):
 if a==0 and B==Z:return 0
 if a in (1,2) and B==(bar[a],)*3:return 1
 return -1
def unit(z,i,j,k,x):
 assert i!=j and int(K*x)==K*x
 z.off.append((max(i,j),min(i,j),k,int(K*x),int(K*x)))
def simple(n):
 z=Block();z.diag=[{} for _ in range(n)];z.cut=n
 return z
class Lift(Model):
 def __init__(self,kind=7):
    assert kind in [7,8,10,0]
    super().__init__(kind)
    assert set(pathsets(0)).issubset(self.X)
    self.prefix=[]
 def psi(self,q,name):return self.id('link',name,ix(q))
 def targets(self,tag,eta,init):
    super().targets(tag,eta,init)
    z=self.blocks[-1][-1]
    for w in init:
        for j in ((1,2)if tag is None else (1,)):
            l=3*j-2;r=5-l
            B=w[l:l+3];C=w[r:r+3];q=form(C) if tag is None else tag
            b=qtype(w[0],B)
            if b<0:continue
            i=z.bins[w]
            for p in range(i,i+S.mult(w,eta)):add(z.diag[p],self.psi(q,b),-1)
            if b:continue
            for sig in (1,-1):
                f,=S.outputs(w,j,sig)
                assert f in z.bins
                u=z.bins[f];M=S.exact(w,j,sig,f,eta)
                for e in range(M.shape[0]):
                    for h in range(M.shape[1]):
                        if M[e,h]:
                            lo,hi=inter(-M[e,h],(Q(1),Q(1)),1)
                            z.off.append((u+e,i+h,self.psi(q,2),lo,hi))
 def gram(self,n,*tag):
    z=simple(n);self.prefix.append((tag,0,z))
    def idx(i,j):return self.id(*tag,min(i,j),max(i,j))
    for i in range(n):
        z.diag[i][idx(i,i)]=1
        for j in range(i):unit(z,i,j,idx(i,j),1)
    return idx
 def build(self):
    super().build()
    yy=self.gram(8,'transverse')
    xx={(d,k):self.gram(4,'paired',d,k)for d,k in product((0,1),repeat=2)}
    groups=[]
    for i,u in enumerate(ib):
        d,a,b=u
        for j,v in enumerate(ib):
            e,h,l=v
            z=simple(3)
            ab=tuple(sorted((d,e)))
            pv=self.id('P',ab);tv=self.id('U',ab)
            z.diag[0][pv]=1
            for f in (1,2):z.diag[f][tv]=1
            for q in (u,v):
                add(z.diag[0],self.psi(q,0),Q(1,2))
                for f in (1,2):
                    add(z.diag[f],self.psi(q,1),Q(1,2))
                    unit(z,0,f,self.psi(q,2),Q(1,2))
            for rho in (yy(i,j),xx[d,e](2*a+h,2*b+l)):
                add(z.diag[0],rho,2*T)
                for f in (1,2):unit(z,0,f,rho,-1)
            groups.append(((u,v),1,z))
    self.single=self.blocks
    self.groups=groups
    self.blocks=self.prefix+self.single+groups
    print('coupled',len(self.labels),len(self.blocks),flush=True)
    return self
 def budget(self,s,k):
    out=super().budget(s,k)
    for g,h in product(ib,repeat=2):
        ab=tuple(sorted((g[k-1],h[k-1])))
        for v in (0,1,2):
            y=s.k[H.key('R',v,v,v,v,g,h)]
            out[self.id('U' if v else 'P',ab)][y]+=2
    return out
def accepted(m,x):
    assert len(x)==len(m.labels)and all(type(v)is int for v in x)
    assert all(x[j]>=0 for j in m.nonneg)
    assert all(sum(x[j]*v for j,v in r.items())>=0 for r in m.lin)
    xx=list(map(abs,x))
    for k,(_,_,z)in enumerate(m.blocks):
        u=Block();u.cut=z.cut
        u.diag=[{j:(-h if x[j]<0 else h)for j,h in d.items()} for d in z.diag]
        u.off=[(i,j,h,-b,-a) if x[h]<0 else (i,j,h,a,b) for i,j,h,a,b in z.off]
        assert cert.checked_block(u,xx),(m.kind,k)
    return Counter(key[0]for key,w in zip(m.labels,x)if w)
def price(s,m,k,x):
    occ=accepted(m,x)
    R=Counter()
    for i,r in m.budget(s,k).items():
        for j,h in r.items():R[j]+=h*x[i]
    assert len(m.labels)==len(x)
    return norm(R),occ
def append(s,plan):
    for mode,P in plan:
        m=Lift(mode).build()
        for k,x in P:
            r,occ=price(s,m,k,x)
            print('shared lift',mode,k,occ,'terms',len(r),flush=True)
            s.ge('lift30.'+str(k),r)

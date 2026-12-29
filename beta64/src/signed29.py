"""Joint, signed seven-link operator pencil. Every integer price is checked on its full support."""
from collections import Counter,defaultdict
from functools import cache
from fractions import Fraction as Q
from itertools import product, combinations,combinations_with_replacement
from math import isqrt,prod
import seven29 as S
from newbase import lam,t,ceil,floor,norm,L
import patch28 as H
if not __debug__:raise SystemExit('Enable assertions')
bar=S.bar
Z=(0,0,0)
def pathsets(kind):
    if kind==10:return pathsets(6)
    if kind in (7,8):return pathsets(0)
    if kind==9:return pathsets(2)+((1,1,1),(2,2,2))
    if kind==0:return tuple((a,a,a)for a in range(3))
    if kind==1:return tuple((0,a,0)for a in range(3))
    if kind==2:return tuple((a,0,a)for a in range(3))
    if kind==3:return tuple((a,b,a)for a,b in product(range(3),repeat=2))
    if kind==4:return tuple(product(range(3),repeat=3))
    if kind==5:return tuple((i,j,i)for i in (1,2)for j in (0,i))+(Z,)
    if kind==6:return pathsets(1)+((1,1,1),(2,2,2))
    raise ValueError
def form(B):return tuple(int(j>0)for j in (B[1],B[0],B[2]))
def inv(B):return tuple(bar[j] for j in B)
def red(a,B):return min((k,*w) for k,u in [(a,B),(bar[a],inv(B))]for w in (u,u[::-1]))
def joint(a,A,B):
    return (min(2,a),)+min(tuple(sorted((u,v)))for u,v in ((A,B),((A[0],A[2],A[1]),(B[0],B[2],B[1]))))
def occ(d,a,b,i):return tuple(z>>i&1 for z in (d,a,b))
@cache
def uset(kind):
    X=pathsets(kind);assert len(set(X))==len(X) and Z in X
    assert all(inv(x)in X and x[::-1]in X for x in X)
    O={B for p in X for sign in (1,-1)for B in product(*(S.out(sign,i) for i in p))}
    return X,tuple(sorted(O.union(X)))
def add(r,i,n):
    r[i]=r.get(i,0)+n
    if not r[i]:del r[i]
def cells(s,k):
    assert k in (1,2)
    R=defaultdict(Counter)
    for (f,d,a,b),(j,h) in H.positions(s).items():
        g=joint(f,occ(d,a,b,0),occ(d,a,b,k))
        R[g][j]+=h
    return R
K=10**16
@cache
def rate(a,B,A,D):
    return tuple((ceil if k else floor)(t[k]**2*prod(lam(L[i])[k]/lam(L[j])[1-k]for i,j in zip((a,*B),(A,*D))),10**28) for k in (0,1))
def bound(x):return isqrt((x.numerator*K**2)//x.denominator)
@cache
def inter(m,q,h):
    z=abs(m)*h*h
    lo=bound(z*q[0]);hi=bound(z*q[1])+1
    return (lo,hi) if m>0 else (-hi,-lo)
def terms(a,B,s):
    r=(a,bar[B[2]],bar[B[1]],bar[B[0]])
    for axis in (0,1):
        if r[1-axis]!=r[3-axis]:continue
        yield axis,0,0,Q(0),floor(3*t[0]**2,10**16)
        for pos in (axis,axis+2):
            i=r[pos] if s>0 else bar[r[pos]]
            for targ,b,w in (((3,0,'.3072814'),(2,'.06','.2308314')) if i==1 else ((5,0,'.4846699'),(0,'.05','.0867726')) if i==2 else ()):
                x=(pos if pos==0 else 4-pos)
                if s<0:targ=bar[targ]
                if pos:targ=bar[targ]
                yield axis,1+x,targ,Q(b),Q(w)
class Block:
    def __init__(self):
        self.bins={};self.diag=[];self.off=[];self.cut=0
    def touch(self,w,l,d):
        if w not in self.bins:
            self.bins[w]=len(self.diag); self.diag.extend([dict(d) for _ in range(l)])
        return self.bins[w]
class Model:
    def __init__(self,kind=0):
        self.kind=kind;self.X,self.O=uset(kind)
        self.var={};self.nonneg=set();self.lin=[];self.labels=[];self.blocks=[]
        self.oth=sorted(set(product((0,1),repeat=3))-{form(Z)})
        self.prepare()
    def id(self,*key):
        if key not in self.var:
            self.var[key]=len(self.labels);self.labels.append(key)
        return self.var[key]
    def D(self,a,B):return self.id('D',red(a,B))
    def G(self,a,l,r):return self.id('G',joint(0 if a==0 else 1 if a<=2 else 2,l,r))
    def transfer(self,a,B,k):
        assert B in self.X
        v=min((e,b,z)for e,c in [(a,B),(bar[a],inv(B))]for b,z in ((c,k),(c[::-1],(k[0],k[2],k[1]))))
        return self.id('split',v)
    def square(self,a,B,k):
        q=Counter({self.D(a,B):1})
        if B in self.X:q[self.transfer(a,B,k)]+=1
        return q
    def center(self,w):
        a=w[0];B=w[1:4];C=w[4:]
        if B not in self.X:B,C=C,B
        assert B in self.X
        d=Counter({self.G(a,form(B),form(C)):1})
        d[self.D(a,C)]+=1
        if C in self.X:d[self.D(a,B)]+=1
        else:d[self.transfer(a,B,form(C))]-=1
        return d
    def prepare(self):
        seen=set()
        def linear(d):
            key=tuple(sorted(d.items()))
            if key in seen:return
            seen.add(key);self.lin.append(d)
        for a in range(6):
            for B in self.O:
                if B not in self.X:self.nonneg.add(self.D(a,B))
            for h in self.oth:
                for k in self.oth:self.nonneg.add(self.G(a,h,k))
                for B in self.X:
                    linear({self.G(a,form(B),h):1,self.transfer(a,B,h):-1})
                    if a>2:linear(self.square(a,B,h))
            for B,C in combinations_with_replacement(self.X,2):
                if a>2:linear(self.center((a,*B,*C)))
        for i,k in enumerate(self.labels):
            if k[0]=='G' and k[1][0]==2:self.nonneg.add(i)
        self.ops={}
        for a,B,s in product(range(3),self.X,(1,-1)):
            for C in [None]+list(self.X):
                J=[]
                for axis,v,u,b,A in terms(a,B,s):
                    if self.kind==7 and B!=Z:continue
                    if self.kind==10 and B not in pathsets(1):continue
                    if self.kind==8 and B!=Z and C!=Z:continue
                    if self.kind==9 and B in ((1,1,1),(2,2,2)):continue
                    if C is not None and (axis!=0 or C[0]!=C[2]):continue
                    cp=lambda j:j if s==1 else bar[j]
                    t1=B if s==1 else inv(B)
                    t2=C if s==1 or C is None else inv(C)
                    mirror=lambda x:None if x is None else x[::-1]
                    rv=6-v if v in (2,4) else v
                    sig=min((t1,t2,v),(mirror(t1),mirror(t2),rv))
                    j=self.id('y' if axis else 'x' if C is None else 'q',cp(a),sig,cp(u),b)
                    self.nonneg.add(j);J.append((j,v,u,b,A))
                self.ops[a,B,s,C]=J
    def budget(self,s,k):
        w=cells(s,k)
        out=defaultdict(Counter)
        for a,B in product(range(6),self.O):
            e=self.D(a,B)
            for n in range(4):out[e][s.sq(a,bar[B[1]],bar[B[2]],bar[B[0]],n)]+=2
        for j,(name,*key) in enumerate(self.labels):
            if name=='G':out[j].update(w[key[0]])
        return out
    def targets(self,tag,eta,init):
        z=Block();self.blocks.append((tag,eta,z))
        for w in init:z.touch(w,S.mult(w,eta),self.center(w) if tag is None else self.square(w[0],w[1:4],tag))
        z.cut=len(z.diag)
        for w in init:
            for j,s in product((1,2)if tag is None else (1,),(1,-1)):
                a=w[0];b0=3*j-2;c0=5-b0
                B=w[b0:b0+3];C=w[c0:c0+3]
                demand=self.ops[a,B,s,None]
                if tag is None:demand=demand+self.ops[a,B,s,C]
                if not demand:continue
                i=z.bins[w]
                for idx,_,_,_,A in demand:
                    for r in range(i,i+S.mult(w,eta)):add(z.diag[r],idx,2*A)
                for f in S.outputs(w,j,s):
                    if not S.mult(f,eta):continue
                    A=f[0];D=f[b0:b0+3]
                    coef=[(u,h+int((A,*D)[v-1]==targ) if v else Q(1)) for u,v,targ,h,_ in demand]
                    if not any(h for _,h in coef):continue
                    M=S.exact(w,j,s,f,eta)
                    if not M.any():continue
                    p=z.touch(f,len(M),self.center(f) if tag is None else self.square(A,D,tag))
                    q=rate(a,B,A,D)
                    for r in range(M.shape[0]):
                        for u in range(M.shape[1]):
                            if not M[r,u]:continue
                            for idx,h in coef:
                                if not h:continue
                                l,b=inter(-M[r,u],q,h)
                                z.off.append((p+r,i+u,idx,l,b))
    def build(self):
        for joint0 in (False,True):
            U=defaultdict(list)
            for a,B,C in product(range(3),self.X,self.X if joint0 else (Z,)):
                w=(a,*B,*C)
                for eta in S.sectors(w):U[eta].append(w)
            for eta,w in sorted(U.items()):
                for k in ([None] if joint0 else self.oth):self.targets(k,eta,w)
        print('model',self.kind,len(self.var),len(self.blocks),len(self.lin),len(self.oth),Counter(i[0]for i in self.labels),'low max',max(r.cut for _,_,r in self.blocks),'largest',max(len(r.diag)for _,_,r in self.blocks),'off',sum(len(r.off)for _,_,r in self.blocks),flush=True)
        return self

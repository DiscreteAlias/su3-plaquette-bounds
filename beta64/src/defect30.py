"""Full ordered-mask deficiency comparison, including its continuum verifier."""
from conditional30 import H,H2,F,cells,BITS,nb,Counter
from math import isqrt
Z=10**12
def family(s):
 g=H.positions(s)
 for d,a,b in cells():
    I=[i for i in BITS if i&a&b&d]
    j,w=g[1,d,a,b]
    v=Counter()
    for i in I:
        j0,u=g[0,d^i,a^i,b^i]
        v[j0]+=u*H2
    yield v,(j,w*F(17+len(I),18))
def linear(s):
 r=Counter()
 for k in range(4):
    r[s.sq(1,1,1,1,k)]+=8
    r[s.sq(0,0,0,0,k)]-=4*H2
 return r
def tangent(s,Fam,prices):
 r=linear(s)
 for (v,(j,h)),t in zip(Fam,prices,strict=True):
    assert type(t)is int and 0<t<=Z
    if t==Z:continue
    x=F(t,Z)
    f=(1-x)**2*(8/x**2+1)
    b=(x-1)*(8/x**4+1/x)
    a=f-b*x**2
    assert a>0 and b<0
    r[j]-=b*h
    for i,c in v.items():r[i]-=a*c
 return nb.norm({j:nb.ceil(q,10**16)for j,q in r.items()if q})
def append(s,plan):
 Fm=list(family(s))
 for p in plan:s.ge('defect30',tangent(s,Fm,p))
def diagnostic(s,z,quiet=False):
 m=z[s.one];R=linear(s)
 slack=sum(z[j]*c for j,c in R.items())/m
 lo=hi=count=0
 scale=10**25
 for v,(j,h) in family(s):
    p=sum(z[i]*c for i,c in v.items())/m;b=h*z[j]/m
    if p<=b:continue
    if b==0:return False
    count+=1
    w=F(isqrt((scale**2*p*b)//1),scale)
    lo+=((max(0,p-w-F(1,scale))**2*(8/b+1/p)*scale)//1)
    hi+=1+((max(0,p-w)**2*(8/b+1/p)*scale)//1)
 if not quiet:print('defect',count,'budget',float(slack/4),'required',lo/(4*scale),hi/(4*scale),flush=True)
 if hi<=slack*scale:return True
 assert lo>slack*scale
 return False

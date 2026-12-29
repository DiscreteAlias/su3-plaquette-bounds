"""All subsets and all nonnegative transverse prices at a real trace ray."""
import adjacent30 as ad
from conditional30 import H,F,cells,BITS,nb,Counter
from math import isfinite
Z=10**8
def layout(s,mode):
 assert type(mode)is int and mode in (1,2)
 n,active=(18,(1,))if mode==1 else (64,(3,5))
 h=sum(ad.COST[r]for r in active)
 data=H.positions(s)
 r=Counter()
 for k in range(4):
    for a in active:
        for w in ad.high.SIG[a]:r[s.sq(w,w,w,w,k)]+=4
    r[s.sq(0,0,0,0,k)]-=4*h
 return n,h,data,r
def ab(x):
 b=x*(4+x)/2
 return 4*x+1-(1+2*x)**2/(1+b),b
def slope(x):
 return (4*(x+1)*(x**3+7*x*x+7*x+2))/((x+2)*(x*x+4*x+2)**2)
def row(s,plan):
 mode,rec=plan;n,h,data,r=layout(s,mode)
 seen=set()
 for d,a,b,J,z in rec:
    assert all(type(k)is int for k in (d,a,b,J,z))
    assert 0<z and 1<=J<=15 and d&a&b&J==J
    assert (d,a,b)not in seen;seen.add((d,a,b))
    u,v=ab(F(z,Z))
    j,w=data[mode,d,a,b];r[j]+=v*F(n-1+J.bit_count(),n)*w
    for i in BITS:
        if i&J:
            j,w=data[0,d^i,a^i,b^i];r[j]-=h*u*w
 return nb.norm({j:nb.ceil(t,10**16)for j,t in r.items()if t})
def append(s,plan):
 for p in plan:s.ge('envelope30.'+str(p[0]),row(s,p))
def test(s,z,mode,verbose=True):
 n,h,data,r=layout(s,mode)
 T=z[s.one];assert T>0 and all(type(v)is int and v>=0 for v in z)
 budget=sum(z[i]*a for i,a in r.items())/T
 def mass(*k):
    j,w=data[k];return w*z[j]/T
 out=[];L=R=0;tests=0
 def val(p,f,x):
    a,b=ab(x);return p*a-f*b
 for d,a,b in cells():
    w=mass(mode,d,a,b)
    pairs=sorted(((h*mass(0,d^i,a^i,b^i),i)for i in BITS if i&d&a&b),reverse=True)
    p=J=0;winner=None;l=r=0
    for k,(t,i)in enumerate(pairs,1):
        J|=i;p+=t;f=w*F(n-1+k,n)
        if p<=f:continue
        assert f>0
        tests+=1
        lo=0;hi=Z
        def sign(j):
            x=F(j,Z)
            return slope(x)*p>f
        while sign(hi):lo=hi;hi*=2
        while hi-lo>1:
            m=(lo+hi)//2
            if sign(m):lo=m
            else:hi=m
        v=F(lo,Z);u=F(hi,Z)
        lower=val(p,f,v)
        upper=lower+(p*slope(v)-f)*(ab(u)[1]-ab(v)[1])
        if lower>l:l=lower;winner=[d,a,b,J,lo]
        r=max(r,upper)
    if winner:out.append(winner)
    Q=10**24;L+=(l*Q)//1;R+=-((-r*Q)//1)
 lower=F(L,4*Q);upper=F(R,4*Q)
 if verbose:print('envelope',mode,'tests',tests,'selected',len(out),'budget',float(budget/4),'required',float(lower),float(upper),flush=True)
 if upper<=budget/4:return True,[]
 assert lower>budget/4
 return False,[mode,out]

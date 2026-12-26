"""An exact outer enclosure of all trial parameters, for feasible points."""
from upgrade import *
from mixed import dim
from model import L
from math import isqrt
from functools import lru_cache
def support(a,b,f,h,o):
    # Concavity gives a global upper bound by a tangent.
    assert o>0 and a>=0 and b>0 and h>=0 and f>=0
    size=10**10; lo=0; hi=size
    def slope(j):
        if not a:return 4*(size-j)**2*h-size**2*o
        v=b*size+(a-b)*j
        return 4*(size-j)**2*(v*v*f+size**2*b*b*h)-v*v*o*(size**2-(size-j)**2)
    while hi-lo>1:
        mid=(hi+lo)//2
        if slope(mid)>0:lo=mid
        else:hi=mid
    u=Q(lo,size)
    if a:
        v=b+(a-b)*u
        m=a*(u*f+b*u/v*h-u*u/(4*(1-u))*o)
        z=a*(f+b*b/(v*v)*h-(1/(1-u)**2-1)*o/4)
    else:
        m=u*h-u/(4*(1-u))*o
        z=h-o/(4*(1-u)**2)
    assert (u==0 or z>=0) and (hi==size or slope(hi)<=0)
    return m+max(0,z)/size
@lru_cache(None)
def lo_weight(i):
    r=L[i]
    return [Q(dim(j)**2,3*dim(r)**2)*A[r]/(A[j]+TA) for j in step(r,False)]
@lru_cache(None)
def beta_weights(i,j):
    return [a*b for a,b in product(lo_weight(i),lo_weight(j))]
def rt(q):
    assert type(q)==Q and q>=0
    z=10**12
    return Q(isqrt(q.numerator*z*z//q.denominator),z)
def continuous(data,x,allinputs=False):
    tab,M,hist=data
    test=Counter();mins={}
    def valid(name,amount,j,kind):
        if amount<=0:raise ArithmeticError((name,j,kind,float(amount)))
        test[name]+=1
        if name not in mins or amount<mins[name]:mins[name]=amount
    for tag,T in tab.items():
        for z,info in enumerate(T):
            i,j,p,f,h,o,t=info
            empty=i==j==0
            if not (empty or allinputs):continue
            P=x[p];assert P>0
            points=(dot(f,x),dot(h,x),dot(o,x))
            for kind,(a,b) in enumerate(coef[:4 if empty else 2]):
                low=support(a,b,*points)
                if empty:
                    gain=dot(capexpr(hist,tag,z,kind),x)
                    valid(tag+' support',gain-low,z,kind)
                else:gain=low
                if kind>=2:continue
                targets=[info]+([T[conjugate(tag,z)]] if kind else [])
                rhs=0
                for tt in targets:
                    weights=beta_weights(*tt[:2])
                    assert len(tt[-1])==len(weights)
                    for (col,w),a0 in zip(tt[-1],weights):
                        assert 0<a0<=w
                        rhs+=rt(P*x[col]*a0)
                valid(tag+' pairing',rhs/(kind+1)-3*T_HI**2*(P+gain),z,kind)
    print('All real weights, including both signs. Strict tests:',test)
    return test,mins


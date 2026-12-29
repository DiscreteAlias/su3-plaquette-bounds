"""All nonnegative prices for a two-plaquette output at each tested arm vector."""
from triangle28 import *
from newbase import ceil
def templates(data,up=True):
    # Keep the individual projected source populations separate.
    a=ceil(18*t[1]**6,10**22) if up else SINGLE
    b=ceil(18*t[1]**10,10**22) if up else RECT
    c=ceil(54*t[1]**11,10**22) if up else charges(2)[1]
    seen=set()
    for d in ZSET[1:]:
        for i,j in combinations([a for a in (1,2,4,8)if a&d],2):
            m=i|j
            for x in elementary():
                W=[k for k in range(16)if m&k==m and x[k]]
                if not W:continue
                def measure(f,v,r):
                    R=Counter()
                    for l,k in product(W,repeat=2):
                        h,z=data[f,d^v,l^v,k^v]
                        R[h]+=z*r*x[k]*x[l]
                    return R
                t0=measure(1,0,1)
                t0.subtract(measure(0,m,c))
                v=[measure(0,i,a),measure(0,j,a),measure(1,m,b)]
                key=tuple(tuple(sorted(r.items())) for r in [t0]+v)
                if key in seen:continue
                seen.add(key)
                yield t0,v
def pass1(p,r):
    # Is p at least the support function of the three allowed Bell weights?
    a=max(r);b=sum(r)-a
    if a<=b:return 10*p>=9*(a+b)
    if a>=81*b:return p>=a
    u=81*(a+b)-80*p
    return u<=0 or u*u<=324*a*b
def verify(s,z):
    val=lambda r:sum(c*z[j]for j,c in r.items())
    out=[pass1(val(r),[val(b) for b in V]) for r,V in templates(positions(s))]
    print('All prices, upper enclosures',len(out),'exceptions',out.count(False),flush=True)
    return all(out)
def append(s):
    ini=len(s.rows);seen=set()
    for r,V in templates(positions(s)):
        for w in weights():
            R=r.copy()
            for h,k in zip(V,w):R.subtract({j:v*k for j,v in h.items()})
            u=norm(R);key=tuple(sorted(u.items()))
            if key not in seen:
                s.ge('trial.all',u);seen.add(key)
    print('continuum search',ini,len(s.rows),flush=True)

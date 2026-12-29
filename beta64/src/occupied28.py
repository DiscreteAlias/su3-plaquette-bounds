"""One occupied central link and empty outer paths. Both signs share a high mass."""
from crossings import ANTI, SINGLET
from patch28 import *
from newbase import lam,floor
from functools import cache
six=lam((2,0))[0];eight=lam((1,1))[0]
Z0=3*t[0]**2
@cache
def coefficients(q):
    a,b,c=q
    assert all(type(k)is int and k>=0 for k in q) and c>0
    def best(d,p,heavy,options):
        mass=Q(d,9);hi=1-mass
        return max(u*u/((v*v*mass/p if v else 0)+w*w*hi/(c*heavy)) for u,v,w in options if p or not v)
    plus=best(3,b*t[0],six,[(2*six,0,1),(ANTI,Q('1.06'),Q('.06')),(Z0,1,1)])
    minus=best(1,a,eight,[(8*eight/3,0,1),(SINGLET,Q('1.05'),Q('.05')),(Z0,1,1)])
    return floor(plus+minus,10**18)
@cache
def two(q):
    a,b,c=q
    assert all(type(k)is int and k>=0 for k in q) and c>0
    ten=lam((3,0))[0];ff=lam((2,1))[0]
    # r_R / 27 for both equal orientations on two paths, shared input fundamental
    x=64/(Q(16,25)*10/(ten*c)+16/(eight*c))
    if a:x=max(x,25/(10/(ten*c)+Q(25,a)))
    y=0
    if b:y=max(324/(24/(t[0]*b)+294/(six*c)),2025/(150/(t[0]*b)+735/(ff*c)))
    return floor(27*t[0]**9*(x+y),10**18)
def formsO(data,d,bit,q):
    assert bit.bit_count() in (1,2) and bit&d==bit
    V={};co=(coefficients if bit.bit_count()==1 else two)(q)
    for a,b in combinations_with_replacement(range(1,16),2):
        if bit&a&b!=bit:continue
        r=Counter()
        for k,h in enumerate(q):
            if h:
                j,z=data[k,d,a,b];r[j]+=z*h
        j,z=data[1,d^bit,a^bit,b^bit];r[j]-=z*co
        V[a,b]=r
    return V
def tests():
    for d in ZSET:
        for bit in range(1,16):
            if bit&d!=bit or bit.bit_count()>2:continue
            yield d,bit,(0,0,1)
            for q in ((1,0,4),(0,1,4),(1,1,1),(1,1,10),(1,1,50),(0,1,24),(1,0,18),(1,2,4)):
                yield d,bit,q
def append(s):
    data=positions(s);ini=len(s.rows);seen=set()
    def emit(r,kind):
        if not r:return
        rr=norm(r);v=tuple(sorted(rr.items()))
        if rr and v not in seen:
            seen.add(v);s.ge('occupied28.'+kind,rr)
    for d,i,q in tests():
        X=formsO(data,d,i,q)
        t0='pair' if i.bit_count()==2 else 'outer'
        if q==(0,0,1):
            for x in elementary():emit(proposal(X,x),t0+'.high')
        else:
            for a in range(16):
                if (a,a)in X:emit(X[a,a],t0+'.mixed')
            emit(proposal(X,[1]*16),t0+'.mixed')
    print('Occupied',ini,len(s.rows),Counter(s.tags[ini:]),flush=True)
def mixed(s):
    from retained28 import pools
    data=positions(s);n=len(s.rows)
    r=[(forms(data,'rect',0,3),{3:51,7:10000,15:92}),
       (forms(data,'single',1,5),{1:442,4:442,11:10000,14:10000}),
       (pools(data,2,2,15,12),{12:10000,13:8,14:8})]
    for V,d in r:
        x=[d.get(i,0)for i in range(16)]
        s.ge('mix28',norm(proposal(V,x)))
    assert len(s.rows)==n+3

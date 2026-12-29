"""Exact pricing of the four projected populations on a seven-link target."""
from patch28 import *
from retained28 import charges
def triangle(data,d,i,j,w):
    assert i!=j and all(k in (1,2,4,8)and k&d for k in (i,j))
    assert len(w)==3 and all(0<=u<=1 for u in w)
    for u,v in combinations(w,2):assert 81*(1-u)*(1-v)>=u*v
    V={}
    for a,b in combinations_with_replacement(range(1,16),2):
        m=i|j
        if m&a&b!=m:continue
        row=Counter()
        def add(f,x,c):
            k,r=data[f,d^x,a^x,b^x];row[k]+=c*r
        add(1,0,1)
        add(0,i,-SINGLE*w[0]);add(0,j,-SINGLE*w[1])
        add(1,m,-RECT*w[2])
        add(0,m,-charges(2)[1])
        V[a,b]=row
    return V
def weights():
    yield (Q(9,10),)*3
    for r in range(3):
        for t0 in (Q(49,50),Q(1),Q(19,20),Q(99,100),Q(999,1000)):
            yield tuple(t0 if i==r else 81*(1-t0)/(81-80*t0) for i in range(3))
def check(s,d=5,i=1,j=4):
    data=positions(s)
    v=triangle(data,d,i,j,(Q(9,10),)*3)
    for name in ['witp28','witt28','witv28']:
        trial(s,read(name),name,v[5,5])
def trial(s,z,name,r):
    pay=sum(c*z[j]for j,c in r.items()if c>0)
    cost=sum(-c*z[j]for j,c in r.items()if c<0)
    print('fixed pair',name,'available',float(pay/z[s.one]),'needed',float(cost/z[s.one]),'ratio',float(cost/pay))
def append(s):
    n=len(s.rows);seen=set();data=positions(s)
    for d in ZSET[1:]:
        for i,j in combinations([a for a in (1,2,4,8)if a&d],2):
            for k,w in enumerate(weights()):
                V=triangle(data,d,i,j,w)
                for x in elementary():
                    if k and sum(x)>1:continue
                    r=norm(proposal(V,x))
                    g=tuple(sorted(r.items()))
                    if r and g not in seen:
                        seen.add(g);s.ge('tri28.'+('uniform' if not k else 'priced'),r)
    print('Triangle',n,len(s.rows),Counter(s.tags[n:]),flush=True)
def peak(s,z,n):
    a=[]
    for i,r in enumerate(s.rows[n:]):
        p=sum(z[j]*c for j,c in r.items()if c>0)
        h=sum(-z[j]*c for j,c in r.items()if c<0)
        a.append((Q(h,p),i))
    u,j=max(a)
    print('Tri peak',float(u),'at offset',j,'fails',sum(v>1 for v,i in a));return u

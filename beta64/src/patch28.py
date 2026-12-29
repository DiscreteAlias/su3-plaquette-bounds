"""Two to four plaquettes at a link. Each integer row has nonnegative pairing."""
from itertools import combinations,combinations_with_replacement,product
from fractions import Fraction as Q
from collections import Counter
from corners27 import key,G,t,norm
from graph19 import ext, read
if not __debug__:raise SystemExit("Assertions required")
SINGLE=18*t[0]**6
RECT=18*t[0]**10
ZSET=(1,3,5,7,15)
def cap(n):
    # Maximum over the possible sign partitions of n paths
    return Q((n//2)*(8+(n+1)//2),9)
def positions(s):
    data={}
    for v,j in s.k.items():
        if v[0]!='wing':continue
        _,f,w=v
        vs=ext.wings(w)
        for u in vs:
            d,a,b=(sum(p<<i for i,p in enumerate(q))for q in zip(*u))
            assert (f,d,a,b) not in data
            data[f,d,a,b]=j,Q(1,len(vs))
    assert len(data)==3*16**3
    return data
def forms(data,mode,f,d):
    assert (mode=='single' and f==1)or(mode=='rect' and f in (0,1,2))or(mode=='joint' and f==1)
    V={}
    for a,b in combinations_with_replacement(range(16),2):
        z=d&a&b
        I=[1<<i for i in range(4)if (1<<i)&z]
        n=len(I)
        if not n or (mode=='rect' and n==1):continue
        row=Counter()
        def add(g,m,q):
            j,r=data[g,d^m,a^m,b^m]
            row[j]+=r*q
        if mode=='single':u=Q(n+8,9)
        elif mode=='rect':u=cap(n)
        else:u=cap(n+1)
        add(f,0,u)
        if mode!='rect':
            for i in I:add(0,i,-SINGLE)
        if mode!='single':
            for i,j in combinations(I,2):add(f,i|j,-RECT)
        V[a,b]=row
    return V
def families():
    for d in ZSET:yield ('single',1,d)
    for d in ZSET[1:]:
        for f in range(3):yield ('rect',f,d)
        yield ('joint',1,d)
def ordered(s):
    for g in G:
        n=1+g[1];C=Q(n+8,9*n);R=Counter()
        for h in G:
            R[s.k[key('J',0,0,0,0,g,h)]]-=SINGLE/2
            for i,j in product(range(4),repeat=2):
                R[s.k[key('J',1,1,i,j,g,h)]]+=C
        yield 'hist',R
def proposal(V,x):
    assert len(x)==16 and all(type(i)is int and i>=0 for i in x)
    R=Counter()
    for (a,b),row in V.items():
        k=x[a]*x[b]*(1+(a!=b))
        if k:
            for j,v in row.items():R[j]+=k*v
    return R
def elementary():
    for a in range(1,16):yield [int(i==a)for i in range(16)]
    for j,k in combinations(range(1,16),2):yield [int(i in (j,k))for i in range(16)]
    for d in range(16):
        if d.bit_count()>2:continue
        for mask in range(16):
            if d&mask==mask:yield [int(i&d==mask)for i in range(16)]
def append(s,plan=()):
    start=len(s.rows);seen=set()
    def emit(tag,r):
        rr=norm(r)
        if not rr:return
        k=tuple(sorted(rr.items()))
        if k in seen:return
        seen.add(k)
        s.ge('patch28.'+tag,rr)
    for t0,r in ordered(s):emit(t0,r)
    data=positions(s)
    allsets={i:forms(data,*i) for i in families()}
    for i,V in allsets.items():
        for x in elementary():emit(i[0],proposal(V,x))
    for i,x in plan:emit('weighted.'+i[0],proposal(allsets[tuple(i)],x))
    print('PATCH',start,len(s.rows),Counter(s.tags[start:]),flush=True)
def failures(s,z,start):
    worst={};num=Counter()
    for k,r in zip(s.tags[start:],s.rows[start:]):
        positive=sum(a*z[i]for i,a in r.items()if a>0)
        cost=sum(-a*z[i]for i,a in r.items()if a<0)
        if cost>positive:
            num[k]+=1
            worst[k]=max(worst.get(k,0),float(cost/positive)if positive else float('inf'))
    print('Failures',sum(num.values()),num,'peak',worst,flush=True)
    return num,worst

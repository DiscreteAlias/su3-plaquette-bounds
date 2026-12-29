"""Force fundamental exchanges from the rotated double vacuum. Include full arm tests."""
from live31 import *
import patch28
K=10**6
def xcol(s,i,j,d):
 R=Counter()
 for a,b in product(range(16),repeat=2):
    if (a|b)&(i|j):continue
    for u,v in pairs(i,j,1):
        key=canon(1,d,i,j,a,b,u,v)
        R[s.k['exchange31',key,0]]+=1
        if a!=b:R[s.k['exchange31',key,1]]-=1
 return R
def addfloor(s):
 data=p.patch.positions(s)
 seen=set();n=len(s.rows)
 for i,j in ((1,2),(1,4)):
    for d in range(16):
        if d&(i|j):continue
        for u0,r0 in ((1,2),(1,4),(1,10),(1,25),(1,70),(1,150),(1,400),(1,900),(1,2000),(1,10000),(1,30000),(125,18000),(135,25000),(150,15000),(150,25000),(150,35000),(160,16000),(170,9000),(120,33000),(135,5000),(150,5000),(150,1000)):
            u=F(u0,100)if u0!=1 else F(1)
            b=F(r0,10000)
            R=xcol(s,i,j,d)
            # ||B^1/2 1||^2 <= (1+1/b) u^2 B00 + (1+b) w'Pw, w=1-u e0.
            t=nb.t[0]**4
            w=t/((1+1/b)*u*u)
            for a,c in product(range(16),repeat=2):
                x=int(not a&(i|j));y=int(not c&(i|j))
                k,v=data[1,d,a,c]
                R[k]+=v*w*((1+b)*(1-u*x)*(1-u*y)-x*y)
            r=nb.norm({k:nb.ceil(c,10**19)for k,c in R.items()if c})
            sig=tuple(sorted(r.items()))
            if sig not in seen:
                seen.add(sig);s.ge('force31',r)
 print('forced',len(s.rows)-n,flush=True)
def row(data,rec):
 f,d,c=rec
 assert type(f)is type(d)is int and f in range(3)and d in range(16)
 assert len(c)==16 and all(type(a)is int for a in c)
 R=Counter()
 for i,j in product(range(16),repeat=2):
    a,v=data[f,d,i,j];R[a]+=c[i]*c[j]*v
 return nb.norm(R)
def append(s,plan):
 data=p.patch.positions(s)
 for rec in plan:
    R=row(data,rec);assert R
    s.ge('arm31.'+str(rec[0]),R)
def blocks(s):
 D=p.patch.positions(s)
 for f,d in product(range(3),(0,1,3,5,7,15)):
    yield f,d,[[D[f,d,a,b]for b in range(16)]for a in range(16)]
def check(s,z):
 from upper19 import pd
 bad=[]
 for f,d,D in blocks(s):
    A=[[int(c*16*z[k])for k,c in row]for row in D]
    assert all(c.denominator<=16 and (16*c).denominator==1 for row in D for k,c in row)
    if not pd(A):bad.append((f,d))
 print('W blocks not strictly positive',bad,flush=True)
 return not bad

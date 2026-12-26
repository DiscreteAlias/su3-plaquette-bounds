"""An exact sparse elimination with pivot choices based on fill-in."""
from fractions import Fraction as F
from math import lcm,gcd
def project(eq,x):
    from collections import defaultdict
    from heapq import heappush,heappop
    rows={i:dict(d)for i,d in enumerate(eq) if d}
    use=defaultdict(set)
    for i,r in rows.items():
        for j in r:use[j].add(i)
    heap=[]
    def push(i):
        d=rows[i]
        if not d:return
        j=min(d,key=lambda c:(len(use[c]),-abs(d[c])*max(float(x[c]),1e-9),c))
        heappush(heap,((len(use[j])-1)*(len(d)-1),len(d),i,j))
    for i in rows:push(i)
    ops=[]
    while heap:
        score,n,i,j=heappop(heap)
        if i not in rows or j not in rows[i]:continue
        d=rows[i]
        if len(d)!=n or (len(use[j])-1)*(n-1)>score:push(i);continue
        del rows[i];ops.append((j,d))
        for t in d:use[t].discard(i)
        for k in sorted(use[j]):
            r=rows[k]
            c,b=d[j],r[j]
            h=gcd(c,b);c//=h;b//=h
            if c!=1:
                for l in r:r[l]*=c
            for l,v in d.items():
                if l not in r:use[l].add(k)
                u=r.get(l,0)-b*v
                if u:r[l]=u
                else:r.pop(l,None);use[l].discard(k)
            if not r:del rows[k];continue
            div=gcd(*r.values())
            if div>1:
                for l in r:r[l]//=div
            push(k)
    print('rank',len(ops),'fill',sum(len(d) for _,d in ops),flush=True)
    y=[round(float(z)*10**18) for z in x]
    for j,d in reversed(ops):
        y[j]=F(-sum(y[l]*v for l,v in d.items() if l!=j),d[j])
    unit=lcm(*(z.denominator for z in y))
    y=[int(z*unit)for z in y];div=gcd(*y)
    return [z//div for z in y]
